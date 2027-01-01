/**
 * Deterministic Texas Hold'em Virtual Chips & Quick Ledger Engine.
 * Enforces:
 *   - Strict chip conservation invariant: sum(chips) + sum(betThisHand) === sum(totalBuyIn)
 *   - Exact Heads-Up (2P) & 3-9P blind/street action orders
 *   - Ante / BB Ante posting with short-stack all-in handling
 *   - Short All-In incomplete raise re-open rule
 *   - Exact Main Pot / Side Pot slicing & auto-refund of uncalled excess
 *   - Split/Chop pot payout with odd-chip clockwise distribution from dealer button
 *   - Full Undo stack (kept host-local so network payloads remain tiny)
 */

export const MAX_SEATS = 9;
export const STREET_LABELS = {
  lobby: '等待开局',
  preflop: '翻牌前',
  flop: '翻牌圈',
  turn: '转牌圈',
  river: '河牌圈',
  showdown: '摊牌分池',
  hand_over: '本手已结'
};

export const SHORT_STREET = {
  lobby: '候场',
  preflop: '翻牌前',
  flop: '翻牌',
  turn: '转牌',
  river: '河牌',
  showdown: '摊牌',
  hand_over: '已结'
};

export function genId(prefix = 'id') {
  const rand = Math.random().toString(36).slice(2, 8);
  return `${prefix}_${Date.now().toString(36)}_${rand}`;
}

export function genRoomCode() {
  return String(Math.floor(100000 + Math.random() * 900000));
}

export function genRoomKey() {
  const chars = 'abcdefghjkmnpqrstuvwxyz23456789';
  let out = '';
  for (let i = 0; i < 8; i++) out += chars[Math.floor(Math.random() * chars.length)];
  return out;
}

function clone(obj) {
  return JSON.parse(JSON.stringify(obj));
}

function sanitizeName(name) {
  const s = String(name || '').trim().replace(/\s+/g, ' ');
  return s ? s.slice(0, 14) : '牌友';
}

function pushSnapshot(state, undoStack) {
  const snap = clone(state);
  delete snap.undoStack;
  delete snap.recentReqIds;
  const next = Array.isArray(undoStack) ? undoStack.slice(-14) : [];
  next.push(snap);
  return next;
}

function findNextEmptySeat(players) {
  const used = new Set(players.map((p) => p.seat));
  for (let s = 0; s < MAX_SEATS; s++) {
    if (!used.has(s)) return s;
  }
  return -1;
}

function playersBySeat(players) {
  return [...players].sort((a, b) => a.seat - b.seat);
}

/**
 * Returns the first player matching predicate clockwise starting strictly after startSeat.
 */
function nextClockwise(players, startSeat, predicate) {
  const sorted = playersBySeat(players);
  if (sorted.length === 0) return null;
  for (let offset = 1; offset <= MAX_SEATS; offset++) {
    const targetSeat = (startSeat + offset) % MAX_SEATS;
    const hit = sorted.find((p) => p.seat === targetSeat && predicate(p));
    if (hit) return hit;
  }
  return null;
}

function isInHand(p) {
  return p.status === 'active' || p.status === 'allin';
}

function isEligibleForNextHand(p) {
  return p.chips > 0 && p.status !== 'sitout';
}

export function getChipInvariant(state) {
  const totalBuyIn = state.players.reduce((s, p) => s + (Number(p.totalBuyIn) || 0), 0);
  const totalChips = state.players.reduce((s, p) => s + (Number(p.chips) || 0), 0);
  const totalBet = state.players.reduce((s, p) => s + (Number(p.betThisHand) || 0), 0);
  return {
    totalBuyIn,
    totalChips,
    totalBet,
    diff: (totalChips + totalBet) - totalBuyIn,
    ok: (totalChips + totalBet) === totalBuyIn
  };
}

/**
 * Computes exact Main Pot and Side Pots from all players' betThisHand values.
 * Folded dead money is included in pot totals, but excluded from eligibleIds.
 * Adjacent slices with identical eligibleIds are merged.
 */
export function computePots(players) {
  const levels = Array.from(
    new Set(players.map((p) => Math.max(0, Math.round(p.betThisHand || 0))).filter((v) => v > 0))
  ).sort((a, b) => a - b);

  if (levels.length === 0) return [];

  const rawPots = [];
  let prev = 0;
  for (const level of levels) {
    let sliceAmount = 0;
    const eligibleIds = [];
    for (const p of players) {
      const bet = Math.max(0, Math.round(p.betThisHand || 0));
      if (bet > prev) {
        sliceAmount += Math.min(bet, level) - prev;
        if (isInHand(p) && bet >= level) {
          eligibleIds.push(p.id);
        }
      }
    }
    if (sliceAmount > 0) {
      eligibleIds.sort();
      const prevPot = rawPots[rawPots.length - 1];
      const sameEligible = prevPot &&
        prevPot.eligibleIds.length === eligibleIds.length &&
        prevPot.eligibleIds.every((id, idx) => id === eligibleIds[idx]);
      if (sameEligible) {
        prevPot.amount += sliceAmount;
      } else {
        rawPots.push({
          index: rawPots.length,
          label: rawPots.length === 0 ? '主池' : `边池 ${rawPots.length}`,
          amount: sliceAmount,
          eligibleIds
        });
      }
    }
    prev = level;
  }

  // Relabel cleanly after merges
  return rawPots.map((pot, idx) => ({
    ...pot,
    index: idx,
    label: idx === 0 ? '主池' : `边池 ${idx}`
  }));
}

export function createRoomState({
  roomCode = genRoomCode(),
  roomKey = genRoomKey(),
  mode = 'chips',
  online = true,
  hostName = '玩家',
  hostId = genId('p'),
  hostToken = genId('t'),
  sb = 10,
  bb = 20,
  ante = 0,
  bbAnte = false,
  defaultBuyIn = 2000,
  unitLabel = '筹码',
  allowSelfRebuy = true
} = {}) {
  const safeSb = Math.max(1, Math.round(Number(sb) || 10));
  const safeBb = Math.max(safeSb, Math.round(Number(bb) || safeSb * 2));
  const safeBuyIn = Math.max(safeBb * 10, Math.round(Number(defaultBuyIn) || 2000));
  const now = Date.now();

  return {
    roomCode: String(roomCode).toUpperCase().slice(0, 6),
    roomKey,
    mode: mode === 'ledger' ? 'ledger' : 'chips',
    online: Boolean(online),
    rev: 1,
    hostId,
    hostEpoch: 1,
    hostHeartbeat: now,
    createdAt: now,
    config: {
      sb: safeSb,
      bb: safeBb,
      ante: Math.max(0, Math.round(Number(ante) || 0)),
      bbAnte: Boolean(bbAnte),
      defaultBuyIn: safeBuyIn,
      unitLabel: String(unitLabel || '筹码').slice(0, 6),
      allowSelfRebuy: Boolean(allowSelfRebuy)
    },
    players: [
      {
        id: hostId,
        name: sanitizeName(hostName),
        token: hostToken,
        seat: 0,
        chips: safeBuyIn,
        totalBuyIn: safeBuyIn,
        buyInCount: 1,
        status: 'waiting',
        betThisStreet: 0,
        betThisHand: 0,
        hasActedThisStreet: false,
        actedAtBet: 0,
        finalChips: null,
        isManaged: false,
        lastSeen: now
      }
    ],
    hand: {
      handNo: 0,
      phase: 'lobby',
      dealerSeat: 0,
      sbId: null,
      bbId: null,
      actingPlayerId: null,
      currentBet: 0,
      minRaiseIncrement: safeBb,
      lastFullRaiseBet: safeBb,
      pots: [],
      lastActionText: '等待牌友入座后开始发牌',
      showdownResult: null
    },
    ledger: {
      settling: false,
      log: [
        {
          id: genId('l'),
          ts: now,
          text: `${sanitizeName(hostName)} 创建房间，初始买入 ${safeBuyIn}`,
          delta: safeBuyIn
        }
      ]
    },
    handLog: [],
    undoStack: [],
    recentReqIds: []
  };
}

function addLedgerLog(state, text, delta = 0) {
  if (!state.ledger) state.ledger = { settling: false, log: [] };
  state.ledger.log.unshift({
    id: genId('l'),
    ts: Date.now(),
    text,
    delta
  });
  if (state.ledger.log.length > 50) state.ledger.log.length = 50;
}

function putInChips(player, amount, { countsTowardStreet = true } = {}) {
  const pay = Math.max(0, Math.min(player.chips, Math.round(amount)));
  player.chips -= pay;
  player.betThisHand += pay;
  if (countsTowardStreet) player.betThisStreet += pay;
  if (player.chips === 0 && player.status === 'active') {
    player.status = 'allin';
  }
  return pay;
}

function autoRefundUncalledPots(state) {
  let pots = computePots(state.players);
  const refundedNotes = [];
  for (const pot of pots) {
    if (pot.eligibleIds.length === 1) {
      const winner = state.players.find((p) => p.id === pot.eligibleIds[0]);
      if (winner) {
        winner.chips += pot.amount;
        winner.betThisHand = Math.max(0, winner.betThisHand - pot.amount);
        winner.betThisStreet = Math.max(0, winner.betThisStreet - pot.amount);
        refundedNotes.push(`${winner.name} 退回未跟注 ${pot.amount}`);
      }
    }
  }
  if (refundedNotes.length > 0) {
    state.hand.pots = computePots(state.players);
  }
  return refundedNotes;
}

function settleInstantSingleWinner(state, winner, reason = '其余弃牌') {
  const totalWon = state.players.reduce((s, p) => s + (p.betThisHand || 0), 0);
  winner.chips += totalWon;
  for (const p of state.players) {
    p.betThisStreet = 0;
    p.betThisHand = 0;
    p.hasActedThisStreet = false;
    p.actedAtBet = 0;
    if (p.status === 'folded' || p.status === 'allin' || p.status === 'active') {
      p.status = p.chips > 0 ? 'waiting' : 'busted';
    }
  }
  state.hand.phase = 'hand_over';
  state.hand.actingPlayerId = null;
  state.hand.currentBet = 0;
  state.hand.pots = [];
  state.hand.showdownResult = {
    handNo: state.hand.handNo,
    totalPot: totalWon,
    payouts: [{ playerId: winner.id, name: winner.name, amount: totalWon, label: reason }],
    ts: Date.now()
  };
  state.hand.lastActionText = `${winner.name} 独揽底池 +${totalWon}`;
  state.handLog.unshift({
    handNo: state.hand.handNo,
    ts: Date.now(),
    summary: `${winner.name} 赢得 ${totalWon}（${reason}）`
  });
  if (state.handLog.length > 30) state.handLog.length = 30;
}

function advanceStreetOrShowdown(state) {
  state.hand.pots = computePots(state.players);
  const contenders = state.players.filter(isInHand);

  if (contenders.length === 1) {
    settleInstantSingleWinner(state, contenders[0], '其余弃牌');
    return;
  }

  const activeWithChips = state.players.filter((p) => p.status === 'active' && p.chips > 0);
  const goShowdown = state.hand.phase === 'river' || activeWithChips.length <= 1;

  if (goShowdown) {
    const notes = autoRefundUncalledPots(state);
    state.hand.pots = computePots(state.players);
    state.hand.phase = 'showdown';
    state.hand.actingPlayerId = null;
    state.hand.currentBet = 0;
    state.hand.showdownResult = null;
    const potSum = state.hand.pots.reduce((s, p) => s + p.amount, 0);
    state.hand.lastActionText = notes.length > 0
      ? `${notes.join('，')} · 请选择赢家分配 ${potSum}`
      : `请点选赢家分配总底池 ${potSum}`;
    return;
  }

  const nextMap = { preflop: 'flop', flop: 'turn', turn: 'river' };
  state.hand.phase = nextMap[state.hand.phase] || 'showdown';
  state.hand.currentBet = 0;
  state.hand.minRaiseIncrement = state.config.bb;
  state.hand.lastFullRaiseBet = 0;
  for (const p of state.players) {
    p.betThisStreet = 0;
    p.hasActedThisStreet = false;
    p.actedAtBet = 0;
  }

  // Post-flop: first active player strictly left of dealer button (heads-up: BB acts first).
  const first = nextClockwise(
    state.players,
    state.hand.dealerSeat,
    (p) => p.status === 'active' && p.chips > 0
  );
  state.hand.actingPlayerId = first ? first.id : null;
  state.hand.lastActionText = `${SHORT_STREET[state.hand.phase]} 轮开始${first ? ` · 等待 ${first.name}` : ''}`;
}

function isBettingRoundComplete(state) {
  const active = state.players.filter((p) => p.status === 'active' && p.chips > 0);
  if (active.length === 0) return true;
  // If only 1 active player has chips and they already matched or exceeded currentBet
  if (active.length === 1 && active[0].betThisStreet >= state.hand.currentBet) {
    // Only complete if they have already acted or nobody else can contest more
    const otherActive = state.players.filter((p) => p.id !== active[0].id && isInHand(p));
    if (otherActive.length === 0) return true;
    if (active[0].hasActedThisStreet) return true;
  }
  return active.every((p) => p.hasActedThisStreet && p.betThisStreet >= state.hand.currentBet);
}

/**
 * Returns valid action metadata for the currently acting player.
 */
export function getLegalActions(state, playerId = state?.hand?.actingPlayerId) {
  if (!state || !playerId) return null;
  const phase = state.hand.phase;
  if (!['preflop', 'flop', 'turn', 'river'].includes(phase)) return null;
  if (state.hand.actingPlayerId !== playerId) return null;
  const p = state.players.find((pl) => pl.id === playerId);
  if (!p || p.status !== 'active') return null;

  const toCall = Math.max(0, state.hand.currentBet - p.betThisStreet);
  const maxTarget = p.betThisStreet + p.chips;
  const canCheck = toCall === 0;
  const canCall = toCall > 0;
  const callAmount = Math.min(toCall, p.chips);

  // Incomplete short all-in re-open check:
  // If player has already acted at the last full raise bet (or higher), they can only call/fold, NOT raise.
  const canReopenRaise = !p.hasActedThisStreet || p.actedAtBet < state.hand.lastFullRaiseBet;
  const minFullRaiseTarget = state.hand.currentBet === 0
    ? state.config.bb
    : state.hand.currentBet + state.hand.minRaiseIncrement;
  const canRaise = canReopenRaise && maxTarget > state.hand.currentBet;
  const canFullRaise = canReopenRaise && maxTarget >= minFullRaiseTarget;
  const minRaiseTo = canFullRaise ? minFullRaiseTarget : maxTarget;

  const potTotal = state.players.reduce((s, pl) => s + (pl.betThisHand || 0), 0);

  return {
    playerId: p.id,
    canFold: true,
    canCheck,
    canCall,
    callAmount,
    toCall,
    callIsAllIn: canCall && callAmount >= p.chips,
    canRaise,
    canFullRaise,
    minRaiseTo,
    maxRaiseTo: maxTarget,
    currentBet: state.hand.currentBet,
    playerBetThisStreet: p.betThisStreet,
    playerChips: p.chips,
    bb: state.config.bb,
    potTotal,
    isPreflop: phase === 'preflop'
  };
}

/**
 * Computes smart quick-sizing raise target amounts for the Raise Drawer.
 */
export function getQuickRaisePresets(legal) {
  if (!legal || !legal.canRaise) return [];
  const { minRaiseTo, maxRaiseTo, bb, potTotal, toCall, playerBetThisStreet, isPreflop, currentBet } = legal;
  const presets = [];

  if (isPreflop && currentBet <= bb) {
    [
      { label: '2.5倍盲', val: Math.round(bb * 2.5) },
      { label: '3倍盲', val: bb * 3 },
      { label: '4倍盲', val: bb * 4 }
    ].forEach((p) => {
      if (p.val >= minRaiseTo && p.val < maxRaiseTo) presets.push(p);
    });
  } else {
    // Pot-relative raise: call first, then add fraction of pot-after-call
    const potAfterCall = potTotal + toCall;
    const base = playerBetThisStreet + toCall;
    [
      { label: '1/3 池', frac: 1 / 3 },
      { label: '1/2 池', frac: 0.5 },
      { label: '2/3 池', frac: 2 / 3 },
      { label: '满池', frac: 1 }
    ].forEach((f) => {
      let target = Math.round((base + potAfterCall * f.frac) / Math.max(1, bb >= 10 ? 5 : 1)) * Math.max(1, bb >= 10 ? 5 : 1);
      if (target < minRaiseTo) target = minRaiseTo;
      if (target < maxRaiseTo && !presets.some((x) => x.val === target)) {
        presets.push({ label: f.label, val: target });
      }
    });
  }

  presets.push({ label: '全下', val: maxRaiseTo, isAllIn: true });
  return presets;
}

/**
 * Applies a command to the room state.
 * Returns { ok: boolean, state, error?: string, event?: string }
 */
export function applyCommand(currentState, cmd, { isHostAuth = false, actorId = null } = {}) {
  const reqId = cmd?.reqId;
  if (reqId && Array.isArray(currentState.recentReqIds) && currentState.recentReqIds.includes(reqId)) {
    return { ok: true, state: currentState, duplicate: true };
  }

  const state = clone(currentState);
  const type = cmd?.type;
  const now = Date.now();
  const isHost = isHostAuth || (actorId && actorId === state.hostId);
  const undoStack = state.undoStack || [];

  const finish = (event = null, saveUndo = false) => {
    state.rev = (state.rev || 1) + 1;
    state.hostHeartbeat = now;
    if (reqId) {
      const ids = Array.isArray(state.recentReqIds) ? state.recentReqIds : [];
      ids.push(reqId);
      if (ids.length > 40) ids.splice(0, ids.length - 40);
      state.recentReqIds = ids;
    }
    state.undoStack = saveUndo ? pushSnapshot(currentState, undoStack) : undoStack;
    return { ok: true, state, event };
  };

  const fail = (error) => ({ ok: false, state: currentState, error });

  switch (type) {
    case 'JOIN': {
      const existing = state.players.find((p) => p.id === cmd.playerId || (cmd.token && p.token === cmd.token));
      if (existing) {
        existing.name = sanitizeName(cmd.name || existing.name);
        existing.lastSeen = now;
        return finish('join');
      }
      if (state.players.length >= MAX_SEATS) return fail('房间已满（最多 9 人）');
      const seat = findNextEmptySeat(state.players);
      if (seat < 0) return fail('没有空余座位');
      const buyIn = Math.max(0, Math.round(Number(cmd.buyIn ?? state.config.defaultBuyIn) || state.config.defaultBuyIn));
      const newPlayer = {
        id: cmd.playerId || genId('p'),
        name: sanitizeName(cmd.name),
        token: cmd.token || genId('t'),
        seat,
        chips: buyIn,
        totalBuyIn: buyIn,
        buyInCount: buyIn > 0 ? 1 : 0,
        status: 'waiting',
        betThisStreet: 0,
        betThisHand: 0,
        hasActedThisStreet: false,
        actedAtBet: 0,
        finalChips: null,
        isManaged: Boolean(cmd.isManaged),
        lastSeen: now
      };
      state.players.push(newPlayer);
      addLedgerLog(state, `${newPlayer.name} 入座，初始买入 ${buyIn}`, buyIn);
      state.hand.lastActionText = `${newPlayer.name} 已入座`;
      return finish('join', false);
    }

    case 'ADD_GUEST': {
      if (state.players.length >= MAX_SEATS) return fail('房间已满（最多 9 人）');
      const seat = findNextEmptySeat(state.players);
      const buyIn = Math.max(0, Math.round(Number(cmd.buyIn ?? state.config.defaultBuyIn)));
      const guest = {
        id: cmd.playerId || genId('g'),
        name: sanitizeName(cmd.name || `牌友${state.players.length + 1}`),
        token: genId('gt'),
        seat,
        chips: buyIn,
        totalBuyIn: buyIn,
        buyInCount: buyIn > 0 ? 1 : 0,
        status: 'waiting',
        betThisStreet: 0,
        betThisHand: 0,
        hasActedThisStreet: false,
        actedAtBet: 0,
        finalChips: null,
        isManaged: true,
        lastSeen: now
      };
      state.players.push(guest);
      addLedgerLog(state, `添加托管 ${guest.name}，买入 ${buyIn}`, buyIn);
      state.hand.lastActionText = `添加 ${guest.name} 入座`;
      return finish('join', true);
    }

    case 'REMOVE_PLAYER': {
      if (state.players.length <= 1) return fail('至少保留 1 位玩家');
      if (['preflop', 'flop', 'turn', 'river', 'showdown'].includes(state.hand.phase) && state.mode === 'chips') {
        return fail('请先结束当前这手牌再移出玩家');
      }
      const target = state.players.find((p) => p.id === cmd.targetId);
      if (!target) return fail('未找到该玩家');
      state.players = state.players.filter((p) => p.id !== cmd.targetId);
      addLedgerLog(state, `移出 ${target.name}（结余 ${target.chips}）`, 0);
      return finish('click', true);
    }

    case 'REBUY': {
      const target = state.players.find((p) => p.id === cmd.targetId);
      if (!target) return fail('未找到玩家');
      const amount = Math.round(Number(cmd.amount));
      if (!amount || amount <= 0) return fail('补码金额必须大于 0');
      target.chips += amount;
      target.totalBuyIn += amount;
      target.buyInCount = (target.buyInCount || 0) + 1;
      if (target.status === 'busted') target.status = 'waiting';
      addLedgerLog(state, `${target.name} 补码 +${amount}（累计 ${target.totalBuyIn}）`, amount);
      state.hand.lastActionText = `${target.name} 补码 +${amount}`;
      return finish('chip', true);
    }

    case 'ADJUST_BUYIN': {
      const target = state.players.find((p) => p.id === cmd.targetId);
      if (!target) return fail('未找到玩家');
      const delta = Math.round(Number(cmd.delta));
      if (!delta) return fail('金额不能为 0');
      if (target.chips + delta < 0) return fail('筹码不能扣为负数');
      target.chips += delta;
      target.totalBuyIn = Math.max(0, target.totalBuyIn + delta);
      if (delta > 0) target.buyInCount = (target.buyInCount || 0) + 1;
      else target.buyInCount = Math.max(0, (target.buyInCount || 1) - 1);
      if (target.chips > 0 && target.status === 'busted') target.status = 'waiting';
      addLedgerLog(state, `${target.name} 调整买入 ${delta > 0 ? '+' : ''}${delta}`, delta);
      return finish('chip', true);
    }

    case 'SET_FINAL_CHIPS': {
      const target = state.players.find((p) => p.id === cmd.targetId);
      if (!target) return fail('未找到玩家');
      const val = Math.max(0, Math.round(Number(cmd.amount) || 0));
      target.finalChips = val;
      if (state.mode === 'ledger') {
        target.chips = val;
      }
      return finish('click', false);
    }

    case 'TOGGLE_SETTLING': {
      state.ledger.settling = Boolean(cmd.settling);
      if (state.ledger.settling) {
        for (const p of state.players) {
          if (state.mode === 'chips') {
            p.finalChips = p.chips + (p.betThisHand || 0);
          } else if (p.finalChips === null || p.finalChips === undefined) {
            p.finalChips = '';
          }
        }
      }
      return finish('click', false);
    }

    case 'TOGGLE_SITOUT': {
      const target = state.players.find((p) => p.id === cmd.targetId);
      if (!target) return fail('未找到玩家');
      if (['preflop', 'flop', 'turn', 'river'].includes(state.hand.phase) && isInHand(target)) {
        return fail('本手牌进行中，请先弃牌或等本手结束');
      }
      target.status = target.status === 'sitout' ? (target.chips > 0 ? 'waiting' : 'busted') : 'sitout';
      state.hand.lastActionText = target.status === 'sitout' ? `${target.name} 已暂离` : `${target.name} 已回归`;
      return finish('click', false);
    }

    case 'UPDATE_CONFIG': {
      if (cmd.sb !== undefined) state.config.sb = Math.max(1, Math.round(Number(cmd.sb) || 10));
      if (cmd.bb !== undefined) state.config.bb = Math.max(state.config.sb, Math.round(Number(cmd.bb) || state.config.sb * 2));
      if (cmd.ante !== undefined) state.config.ante = Math.max(0, Math.round(Number(cmd.ante) || 0));
      if (cmd.bbAnte !== undefined) state.config.bbAnte = Boolean(cmd.bbAnte);
      if (cmd.defaultBuyIn !== undefined) state.config.defaultBuyIn = Math.max(state.config.bb, Math.round(Number(cmd.defaultBuyIn) || 2000));
      if (cmd.unitLabel !== undefined) state.config.unitLabel = String(cmd.unitLabel || '筹码').slice(0, 6);
      if (cmd.allowSelfRebuy !== undefined) state.config.allowSelfRebuy = Boolean(cmd.allowSelfRebuy);
      return finish('click', false);
    }

    case 'SWITCH_MODE': {
      if (state.mode === 'chips' && ['preflop', 'flop', 'turn', 'river', 'showdown'].includes(state.hand.phase)) {
        return fail('请先结束当前这手牌再切换模式');
      }
      state.mode = cmd.mode === 'ledger' ? 'ledger' : 'chips';
      state.ledger.settling = false;
      return finish('click', true);
    }

    case 'START_HAND': {
      if (state.mode !== 'chips') return fail('当前为极速记账模式');
      if (['preflop', 'flop', 'turn', 'river', 'showdown'].includes(state.hand.phase)) {
        return fail('当前手牌尚未结束');
      }

      const eligible = playersBySeat(state.players).filter(isEligibleForNextHand);
      if (eligible.length < 2) return fail('至少需要 2 位有筹码且在座的玩家');

      // Rotate dealer button clockwise
      let dealer = null;
      if (state.hand.handNo === 0) {
        dealer = eligible[0];
      } else {
        dealer = nextClockwise(eligible, state.hand.dealerSeat, () => true) || eligible[0];
      }

      const isHeadsUp = eligible.length === 2;
      const sbPlayer = isHeadsUp ? dealer : nextClockwise(eligible, dealer.seat, () => true);
      const bbPlayer = nextClockwise(eligible, sbPlayer.seat, () => true);

      // Reset statuses for new hand
      for (const p of state.players) {
        p.betThisStreet = 0;
        p.betThisHand = 0;
        p.hasActedThisStreet = false;
        p.actedAtBet = 0;
        if (isEligibleForNextHand(p)) {
          p.status = 'active';
        } else if (p.status !== 'sitout') {
          p.status = p.chips > 0 ? 'waiting' : 'busted';
        }
      }

      state.hand.handNo = (state.hand.handNo || 0) + 1;
      state.hand.phase = 'preflop';
      state.hand.dealerSeat = dealer.seat;
      state.hand.sbId = sbPlayer.id;
      state.hand.bbId = bbPlayer.id;
      state.hand.showdownResult = null;

      // Post Ante before blinds (does not count toward street raise level)
      const anteVal = Math.max(0, state.config.ante || 0);
      if (anteVal > 0) {
        if (state.config.bbAnte) {
          putInChips(bbPlayer, anteVal, { countsTowardStreet: false });
        } else {
          for (const p of eligible) {
            putInChips(p, anteVal, { countsTowardStreet: false });
          }
        }
      }

      // Post Blinds (counts toward pre-flop betThisStreet)
      const sbPaid = putInChips(sbPlayer, state.config.sb, { countsTowardStreet: true });
      const bbPaid = putInChips(bbPlayer, state.config.bb, { countsTowardStreet: true });

      state.hand.currentBet = Math.max(sbPaid, bbPaid, state.config.bb);
      state.hand.minRaiseIncrement = state.config.bb;
      state.hand.lastFullRaiseBet = state.hand.currentBet;
      state.hand.pots = computePots(state.players);

      // Check if blinds put everyone/almost everyone all-in immediately
      const activeWithChips = state.players.filter((p) => p.status === 'active' && p.chips > 0);
      if (activeWithChips.length <= 1 && state.players.filter(isInHand).length >= 2) {
        advanceStreetOrShowdown(state);
        return finish('chip', true);
      }

      // Pre-flop action order:
      // Heads-up: BTN/SB acts first. 3+: first active player left of BB acts first.
      const startSeat = isHeadsUp ? (dealer.seat + MAX_SEATS - 1) % MAX_SEATS : bbPlayer.seat;
      const first = isHeadsUp
        ? (sbPlayer.status === 'active' ? sbPlayer : bbPlayer)
        : nextClockwise(state.players, bbPlayer.seat, (p) => p.status === 'active' && p.chips > 0);

      state.hand.actingPlayerId = first ? first.id : null;
      state.hand.lastActionText = `第 ${state.hand.handNo} 手 · ${sbPlayer.name}小盲${sbPaid} / ${bbPlayer.name}大盲${bbPaid}`;
      return finish('chip', true);
    }

    case 'ACTION': {
      const { phase } = state.hand;
      if (!['preflop', 'flop', 'turn', 'river'].includes(phase)) return fail('当前不在下注阶段');
      const actingId = state.hand.actingPlayerId;
      const player = state.players.find((p) => p.id === actingId);
      if (!player) return fail('无当前行动玩家');

      const authorized = isHost || player.isManaged || Boolean(cmd.proxy) || (actorId && actorId === actingId);
      if (!authorized) return fail(`当前轮到 ${player.name} 行动`);

      const legal = getLegalActions(state, actingId);
      if (!legal) return fail('当前无法行动');

      const action = cmd.action;
      let soundEvent = 'click';

      if (action === 'fold') {
        player.status = 'folded';
        player.hasActedThisStreet = true;
        player.actedAtBet = state.hand.currentBet;
        state.hand.lastActionText = `${player.name} 弃牌`;
        soundEvent = 'fold';
      } else if (action === 'check') {
        if (!legal.canCheck) return fail(`当前需跟注 ${legal.callAmount}，不能过牌`);
        player.hasActedThisStreet = true;
        player.actedAtBet = state.hand.currentBet;
        state.hand.lastActionText = `${player.name} 过牌`;
        soundEvent = 'check';
      } else if (action === 'call') {
        if (!legal.canCall) return fail('无需跟注，请选择过牌');
        const paid = putInChips(player, legal.callAmount, { countsTowardStreet: true });
        player.hasActedThisStreet = true;
        player.actedAtBet = state.hand.currentBet;
        state.hand.lastActionText = player.status === 'allin'
          ? `${player.name} 跟注全下 ${paid}`
          : `${player.name} 跟注 ${paid}`;
        soundEvent = 'chip';
      } else if (action === 'raise' || action === 'allin') {
        const targetBet = action === 'allin'
          ? legal.maxRaiseTo
          : Math.round(Number(cmd.amount));

        if (!Number.isFinite(targetBet)) return fail('加注金额无效');
        if (targetBet <= state.hand.currentBet) {
          // If player hits all-in with stack <= currentBet, treat as call/all-in
          if (action === 'allin' && legal.canCall) {
            const paid = putInChips(player, legal.callAmount, { countsTowardStreet: true });
            player.hasActedThisStreet = true;
            player.actedAtBet = state.hand.currentBet;
            state.hand.lastActionText = `${player.name} 全下 ${paid}`;
            soundEvent = 'chip';
          } else {
            return fail('加注目标必须高于当前注额');
          }
        } else {
          if (!legal.canRaise) return fail('对手为短码未满额全下，本轮无法再加注');
          const clampedTarget = Math.min(targetBet, legal.maxRaiseTo);
          const isAllIn = clampedTarget === legal.maxRaiseTo;
          if (!isAllIn && clampedTarget < legal.minRaiseTo) {
            return fail(`最小加注至 ${legal.minRaiseTo}`);
          }

          const prevBet = state.hand.currentBet;
          const raiseDiff = clampedTarget - prevBet;
          const isFullRaise = raiseDiff >= state.hand.minRaiseIncrement;

          putInChips(player, clampedTarget - player.betThisStreet, { countsTowardStreet: true });
          state.hand.currentBet = Math.max(state.hand.currentBet, player.betThisStreet);

          if (isFullRaise) {
            state.hand.minRaiseIncrement = raiseDiff;
            state.hand.lastFullRaiseBet = state.hand.currentBet;
            // Reset other active players' acted status (re-opens action)
            for (const other of state.players) {
              if (other.id !== player.id && other.status === 'active') {
                other.hasActedThisStreet = false;
              }
            }
          }

          player.hasActedThisStreet = true;
          player.actedAtBet = state.hand.currentBet;

          const verb = prevBet === 0 ? '下注' : '加注至';
          state.hand.lastActionText = isAllIn
            ? `${player.name} 全下至 ${player.betThisStreet}`
            : `${player.name} ${verb} ${player.betThisStreet}`;
          soundEvent = 'chip';
        }
      } else {
        return fail('未知操作');
      }

      state.hand.pots = computePots(state.players);

      const contenders = state.players.filter(isInHand);
      if (contenders.length === 1) {
        settleInstantSingleWinner(state, contenders[0], '其余弃牌');
        return finish('win', true);
      }

      if (isBettingRoundComplete(state)) {
        advanceStreetOrShowdown(state);
        return finish(state.hand.phase === 'showdown' ? 'turn' : soundEvent, true);
      }

      const next = nextClockwise(
        state.players,
        player.seat,
        (p) => p.status === 'active' && p.chips > 0
      );
      state.hand.actingPlayerId = next ? next.id : null;
      return finish(soundEvent, true);
    }

    case 'CLAIM_POT': {
      if (!['preflop', 'flop', 'turn', 'river', 'showdown'].includes(state.hand.phase)) {
        return fail('当前不在牌局中');
      }
      const totalPotSum = state.players.reduce((s, p) => s + (p.betThisHand || 0), 0);
      if (totalPotSum <= 0) return fail('当前底池为空');

      const rawIds = Array.isArray(cmd.winnerIds) && cmd.winnerIds.length > 0
        ? cmd.winnerIds
        : [cmd.winnerId || actorId];
      const validIds = Array.from(new Set(rawIds.filter((id) => state.players.some((p) => p.id === id))));
      if (validIds.length === 0) return fail('请选择至少 1 位收池玩家');

      // Order clockwise left of dealer button for odd-chip distribution
      const orderedWinners = [];
      for (let offset = 1; offset <= MAX_SEATS; offset++) {
        const seat = (state.hand.dealerSeat + offset) % MAX_SEATS;
        const hit = state.players.find((p) => p.seat === seat && validIds.includes(p.id));
        if (hit) orderedWinners.push(hit);
      }

      const share = Math.floor(totalPotSum / orderedWinners.length);
      const remainder = totalPotSum % orderedWinners.length;
      const payouts = orderedWinners.map((w, idx) => {
        const award = share + (idx < remainder ? 1 : 0);
        w.chips += award;
        return {
          playerId: w.id,
          name: w.name,
          amount: award,
          label: orderedWinners.length > 1 ? '平分底池' : '收回底池'
        };
      });

      for (const p of state.players) {
        p.betThisStreet = 0;
        p.betThisHand = 0;
        p.hasActedThisStreet = false;
        p.actedAtBet = 0;
        if (p.status !== 'sitout') {
          p.status = p.chips > 0 ? 'waiting' : 'busted';
        }
      }

      state.hand.phase = 'hand_over';
      state.hand.actingPlayerId = null;
      state.hand.currentBet = 0;
      state.hand.pots = [];
      state.hand.showdownResult = {
        handNo: state.hand.handNo,
        totalPot: totalPotSum,
        payouts,
        ts: now
      };
      const summary = orderedWinners.length === 1
        ? `${payouts[0].name} 收回底池 +${payouts[0].amount}`
        : `平分底池：${payouts.map((x) => `${x.name} +${x.amount}`).join('，')}`;
      state.hand.lastActionText = summary;
      state.handLog.unshift({
        handNo: state.hand.handNo,
        ts: now,
        summary
      });
      if (state.handLog.length > 30) state.handLog.length = 30;
      return finish('win', true);
    }

    case 'RESOLVE_SHOWDOWN': {
      if (state.hand.phase !== 'showdown') return fail('当前不在摊牌分池阶段');
      const pots = state.hand.pots || [];
      const winnersByPot = cmd.winnersByPot || {};
      const totalPotSum = pots.reduce((s, p) => s + p.amount, 0);

      // Validate every pot has at least one valid eligible winner
      for (const pot of pots) {
        const chosen = Array.isArray(winnersByPot[pot.index]) ? winnersByPot[pot.index] : [];
        const valid = chosen.filter((id) => pot.eligibleIds.includes(id));
        if (valid.length === 0) {
          return fail(`请为「${pot.label}」选择至少 1 位赢家`);
        }
      }

      const payoutsByPlayer = new Map();
      for (const pot of pots) {
        const validIds = Array.from(new Set(winnersByPot[pot.index].filter((id) => pot.eligibleIds.includes(id))));
        // Order winners clockwise starting immediately left of dealer button for odd-chip rule
        const orderedWinners = [];
        for (let offset = 1; offset <= MAX_SEATS; offset++) {
          const seat = (state.hand.dealerSeat + offset) % MAX_SEATS;
          const hit = state.players.find((p) => p.seat === seat && validIds.includes(p.id));
          if (hit) orderedWinners.push(hit);
        }
        const share = Math.floor(pot.amount / orderedWinners.length);
        const remainder = pot.amount % orderedWinners.length;

        orderedWinners.forEach((w, idx) => {
          const award = share + (idx < remainder ? 1 : 0);
          w.chips += award;
          const prev = payoutsByPlayer.get(w.id) || { playerId: w.id, name: w.name, amount: 0, labels: [] };
          prev.amount += award;
          prev.labels.push(orderedWinners.length > 1 ? `${pot.label}平分` : pot.label);
          payoutsByPlayer.set(w.id, prev);
        });
      }

      // Clean up hand state
      for (const p of state.players) {
        p.betThisStreet = 0;
        p.betThisHand = 0;
        p.hasActedThisStreet = false;
        p.actedAtBet = 0;
        if (p.status !== 'sitout') {
          p.status = p.chips > 0 ? 'waiting' : 'busted';
        }
      }

      const payouts = Array.from(payoutsByPlayer.values()).map((x) => ({
        playerId: x.playerId,
        name: x.name,
        amount: x.amount,
        label: x.labels.join(' · ')
      }));

      state.hand.phase = 'hand_over';
      state.hand.actingPlayerId = null;
      state.hand.currentBet = 0;
      state.hand.pots = [];
      state.hand.showdownResult = {
        handNo: state.hand.handNo,
        totalPot: totalPotSum,
        payouts,
        ts: now
      };
      const summary = payouts.map((x) => `${x.name} +${x.amount}`).join('，');
      state.hand.lastActionText = `本手结算：${summary}`;
      state.handLog.unshift({
        handNo: state.hand.handNo,
        ts: now,
        summary
      });
      if (state.handLog.length > 30) state.handLog.length = 30;
      return finish('win', true);
    }

    case 'UNDO': {
      if (!undoStack || undoStack.length === 0) return fail('没有可撤回的操作');
      const prev = undoStack.pop();
      prev.rev = (state.rev || 1) + 1;
      prev.hostHeartbeat = now;
      prev.undoStack = undoStack;
      prev.recentReqIds = state.recentReqIds || [];
      const actor = state.players.find((p) => p.id === actorId);
      prev.hand.lastActionText = actor ? `${actor.name} 撤回了上一步` : '已撤回上一步操作';
      return { ok: true, state: prev, event: 'click' };
    }

    case 'HEARTBEAT': {
      if (!isHost) return fail('同步心跳校验失败');
      state.hostHeartbeat = now;
      state.rev = (state.rev || 1) + 1;
      return { ok: true, state };
    }

    case 'RESET_TABLE': {
      const base = state.config.defaultBuyIn;
      for (const p of state.players) {
        p.chips = base;
        p.totalBuyIn = base;
        p.buyInCount = 1;
        p.betThisStreet = 0;
        p.betThisHand = 0;
        p.hasActedThisStreet = false;
        p.actedAtBet = 0;
        p.finalChips = null;
        p.status = p.status === 'sitout' ? 'sitout' : 'waiting';
      }
      state.hand = {
        handNo: 0,
        phase: 'lobby',
        dealerSeat: 0,
        sbId: null,
        bbId: null,
        actingPlayerId: null,
        currentBet: 0,
        minRaiseIncrement: state.config.bb,
        lastFullRaiseBet: state.config.bb,
        pots: [],
        lastActionText: '牌桌已重置，准备新一轮',
        showdownResult: null
      };
      state.ledger = {
        settling: false,
        log: [{ id: genId('l'), ts: now, text: `重置牌桌，每人重新记买入 ${base}`, delta: base }]
      };
      state.handLog = [];
      state.undoStack = [];
      return finish('click', false);
    }

    case 'TAKEOVER_HOST': {
      state.hostId = cmd.newHostId;
      state.hostEpoch = (state.hostEpoch || 1) + 1;
      state.hostHeartbeat = now;
      state.rev = (state.rev || 1) + 1;
      state.hand.lastActionText = '已恢复同步连接';
      return { ok: true, state, event: 'turn' };
    }

    default:
      return fail(`未知指令: ${type}`);
  }
}

/**
 * Strips private host-only undo stack & request cache before publishing over MQTT.
 */
export function compactStateForNetwork(state) {
  const out = clone(state);
  out.canUndo = Array.isArray(state.undoStack) && state.undoStack.length > 0;
  delete out.undoStack;
  if (out.players) {
    out.players = out.players.map((p) => {
      const safe = { ...p };
      delete safe.token; // Never leak secret player tokens in retained state!
      return safe;
    });
  }
  return out;
}
