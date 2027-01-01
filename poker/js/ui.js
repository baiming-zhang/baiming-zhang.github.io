/**
 * 德州扑克筹码与记账界面模板（无主持人模式，人人可自主收池、撤回与开局）。
 */

import { getLegalActions, getQuickRaisePresets, SHORT_STREET } from './engine.js';
import { computeLedgerSummary, computeMinTransfers, formatNum, formatSigned } from './settlement.js';
import { generateQrSvg } from './qr.js';
import { renderHandsGuideHtml } from './hands.js';
import { buildInviteUrl } from './network.js';

export const ICONS = {
  chips: `<svg class="icon-svg" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.7"><circle cx="12" cy="12" r="9"/><circle cx="12" cy="12" r="5.2"/><path d="M12 3v3.5M12 17.5V21M3 12h3.5M17.5 12H21M5.6 5.6l2.5 2.5M15.9 15.9l2.5 2.5M18.4 5.6l-2.5 2.5M8.1 15.9l-2.5 2.5"/></svg>`,
  ledger: `<svg class="icon-svg" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.7"><rect x="4" y="3" width="16" height="18" rx="2.5"/><path d="M8 8h8M8 12h8M8 16h5"/></svg>`,
  qr: `<svg class="icon-svg" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.7"><rect x="3.5" y="3.5" width="6.5" height="6.5" rx="1"/><rect x="14" y="3.5" width="6.5" height="6.5" rx="1"/><rect x="3.5" y="14" width="6.5" height="6.5" rx="1"/><path d="M14 14h2.5v2.5H14zM18.5 14H20.5v2.5h-2zM14 18.5h2.5V20.5H14zM18.5 18.5H20.5V20.5h-2z"/></svg>`,
  cards: `<svg class="icon-svg" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.7"><rect x="3.5" y="5" width="11" height="15" rx="2"/><path d="M14.5 7.5l5 1.4a2 2 0 0 1 1.4 2.5L18 20a2 2 0 0 1-2.5 1.4l-2-.6"/><path d="M9 10.5c-.9.9-2 1.8-2 2.7a1.3 1.3 0 0 0 2 1.1 1.3 1.3 0 0 0 2-1.1c0-.9-1.1-1.8-2-2.7z" fill="currentColor" stroke="none"/></svg>`,
  settings: `<svg class="icon-svg" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.7"><circle cx="12" cy="12" r="3.2"/><path d="M19.4 15a1.65 1.65 0 0 0 .33 1.82l.06.06a2 2 0 1 1-2.83 2.83l-.06-.06a1.65 1.65 0 0 0-1.82-.33 1.65 1.65 0 0 0-1 1.51V21a2 2 0 1 1-4 0v-.09a1.65 1.65 0 0 0-1-1.51 1.65 1.65 0 0 0-1.82.33l-.06.06a2 2 0 1 1-2.83-2.83l.06-.06a1.65 1.65 0 0 0 .33-1.82 1.65 1.65 0 0 0-1.51-1H3a2 2 0 1 1 0-4h.09a1.65 1.65 0 0 0 1.51-1 1.65 1.65 0 0 0-.33-1.82l-.06-.06a2 2 0 1 1 2.83-2.83l.06.06a1.65 1.65 0 0 0 1.82.33H9a1.65 1.65 0 0 0 1-1.51V3a2 2 0 1 1 4 0v.09a1.65 1.65 0 0 0 1 1.51 1.65 1.65 0 0 0 1.82-.33l.06-.06a2 2 0 1 1 2.83 2.83l-.06.06a1.65 1.65 0 0 0-.33 1.82V9c.26.6.77 1.02 1.51 1H21a2 2 0 1 1 0 4h-.09a1.65 1.65 0 0 0-1.51 1z"/></svg>`,
  soundOn: `<svg class="icon-svg" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.7"><path d="M11 5L6 9H3v6h3l5 4V5z"/><path d="M15.5 8.5a5 5 0 0 1 0 7M18.8 5.2a9.5 9.5 0 0 1 0 13.6"/></svg>`,
  soundOff: `<svg class="icon-svg" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.7"><path d="M11 5L6 9H3v6h3l5 4V5z"/><path d="M21 9l-6 6M15 9l6 6"/></svg>`,
  undo: `<svg class="icon-svg" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.7"><path d="M3 10h10a5 5 0 1 1 0 10h-2"/><path d="M7 6l-4 4 4 4"/></svg>`,
  close: `<svg class="icon-svg" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.8"><path d="M18 6L6 18M6 6l12 12"/></svg>`,
  plus: `<svg class="icon-svg" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.9"><path d="M12 5v14M5 12h14"/></svg>`,
  enter: `<svg class="icon-svg" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.7"><path d="M15 3h4a2 2 0 0 1 2 2v14a2 2 0 0 1-2 2h-4M10 17l5-5-5-5M15 12H3"/></svg>`
};

function esc(str) {
  return String(str ?? '')
    .replace(/&/g, '&amp;')
    .replace(/</g, '&lt;')
    .replace(/>/g, '&gt;')
    .replace(/"/g, '&quot;');
}

function getSeatCoords(count) {
  const presets = {
    1: [[50, 88]],
    2: [[50, 88], [50, 12]],
    3: [[50, 88], [15, 30], [85, 30]],
    4: [[50, 88], [13, 50], [50, 12], [87, 50]],
    5: [[50, 88], [12, 62], [22, 18], [78, 18], [88, 62]],
    6: [[50, 88], [12, 66], [12, 28], [50, 11], [88, 28], [88, 66]],
    7: [[50, 88], [13, 68], [11, 35], [30, 12], [70, 12], [89, 35], [87, 68]],
    8: [[50, 88], [15, 72], [10, 44], [21, 17], [50, 10], [79, 17], [90, 44], [85, 72]],
    9: [[50, 88], [15, 74], [10, 50], [14, 24], [36, 11], [64, 11], [86, 24], [90, 50], [85, 74]]
  };
  return presets[Math.max(1, Math.min(9, count))];
}

function getBetChipCoord(x, y) {
  const cx = 50;
  const cy = 49;
  const dx = cx - x;
  const dy = cy - y;
  // Pull bet chip further inward for left/right edge seats so it never collides with the seat card
  const t = Math.abs(dx) > 25 ? 0.44 : 0.34;
  return [x + dx * t, y + dy * t];
}

function hasUndoAvailable(state) {
  return Boolean(state?.canUndo || (Array.isArray(state?.undoStack) && state.undoStack.length > 0));
}

export function renderHomeScreen({ savedSession, muted }) {
  return `
    <div class="home-screen">
      <div class="home-top-actions">
        <button class="pill-ghost-btn" data-action="toggle-mute" aria-label="音效开关">
          ${muted ? ICONS.soundOff : ICONS.soundOn}
          <span>${muted ? '静音' : '音效'}</span>
        </button>
      </div>

      <div class="home-center">
        <div class="brand-hero">
          <div class="brand-crest">
            <img src="./assets/icon.svg" alt="德州扑克">
          </div>
          <div class="brand-wordmark">德州扑克</div>
          <div class="brand-subtitle">虚拟筹码 · 记分清算</div>
        </div>

        ${savedSession ? `
          <div class="resume-banner">
            <div class="resume-info">
              <div class="resume-label">上次牌局</div>
              <div class="resume-meta">${esc(savedSession.state?.roomCode || '')} · ${savedSession.state?.mode === 'ledger' ? '极速记账' : '虚拟筹码'} · ${esc(savedSession.playerName || '')}</div>
            </div>
            <div class="resume-btns">
              <button class="mini-gold-btn" data-action="resume-session">重返</button>
              <button class="small-btn" data-action="clear-session">清除</button>
            </div>
          </div>
        ` : ''}

        <div class="home-card-stack">
          <button class="mode-action-card primary" data-action="open-create-modal" data-mode="chips">
            <div class="mode-icon-box">${ICONS.chips}</div>
            <div class="mode-card-text">
              <div class="mode-card-title">创建牌桌</div>
              <div class="mode-card-sub">虚拟筹码 · 自主收池 · 自动拆边池</div>
            </div>
            <span class="mode-chevron">›</span>
          </button>

          <button class="mode-action-card" data-action="open-join-modal">
            <div class="mode-icon-box">${ICONS.enter}</div>
            <div class="mode-card-text">
              <div class="mode-card-title">加入房间</div>
              <div class="mode-card-sub">输入 6 位数字房间号或扫码入座</div>
            </div>
            <span class="mode-chevron">›</span>
          </button>

          <div class="home-quick-links">
            <button class="quick-tile-btn" data-action="open-create-modal" data-mode="ledger">
              ${ICONS.ledger}
              <span>极速记账</span>
            </button>
            <button class="quick-tile-btn" data-action="open-guide" data-tab="ranks">
              ${ICONS.cards}
              <span>牌型介绍</span>
            </button>
          </div>
        </div>
      </div>

      <div class="home-spacer"></div>
    </div>
  `;
}

function renderTopBar({ state, netStatus, muted }) {
  const modeText = state.mode === 'ledger' ? '记账' : `${state.config.sb}/${state.config.bb}`;
  const statusClass = state.online ? netStatus : 'offline';
  return `
    <header class="top-bar">
      <div class="top-bar-left">
        <button class="room-chip-btn" data-action="open-invite" title="查看房间二维码">
          <span class="status-dot ${statusClass}"></span>
          <span class="tabular">${state.online ? esc(state.roomCode) : '单机桌'}</span>
        </button>
        <span class="blind-pill tabular">${esc(modeText)}${state.config.ante > 0 && state.mode === 'chips' ? ` (${state.config.ante})` : ''}</span>
      </div>
      <div class="top-bar-actions">
        ${hasUndoAvailable(state) ? `
          <button class="icon-btn" data-action="undo" title="撤回上一步" aria-label="撤回">${ICONS.undo}</button>
        ` : ''}
        <button class="icon-btn gold-accent" data-action="open-guide" data-tab="ranks" title="牌型介绍" aria-label="牌型介绍">${ICONS.cards}</button>
        <button class="icon-btn" data-action="open-settle-modal" title="账本与结算" aria-label="账本与结算">${ICONS.ledger}</button>
        <button class="icon-btn" data-action="open-invite" title="扫码邀请" aria-label="邀请">${ICONS.qr}</button>
        <button class="icon-btn" data-action="toggle-mute" title="音效开关" aria-label="音效">${muted ? ICONS.soundOff : ICONS.soundOn}</button>
        <button class="icon-btn" data-action="open-settings" title="牌桌设置" aria-label="设置">${ICONS.settings}</button>
      </div>
    </header>
  `;
}

export function renderVirtualTable({ state, myId, netStatus, muted, hostStale, uiState }) {
  const players = [...state.players].sort((a, b) => a.seat - b.seat);
  const myIndex = players.findIndex((p) => p.id === myId);
  const rotated = myIndex >= 0
    ? [...players.slice(myIndex), ...players.slice(0, myIndex)]
    : players;
  const coords = getSeatCoords(rotated.length);

  const potTotal = state.players.reduce((s, p) => s + (p.betThisHand || 0), 0);
  const sidePots = (state.hand.pots || []).filter((p) => p.amount > 0);
  const phase = state.hand.phase;
  const hasAllIn = state.players.some((p) => p.status === 'allin');
  const showSidePots = sidePots.length > 1 && (phase === 'showdown' || hasAllIn);
  const canClaimPot = ['preflop', 'flop', 'turn', 'river', 'showdown'].includes(phase) && potTotal > 0;

  const streets = ['preflop', 'flop', 'turn', 'river', 'showdown'];
  const activeStreetIdx = streets.indexOf(phase);

  const seatsHtml = rotated.map((p, idx) => {
    const [x, y] = coords[idx];
    const isMe = p.id === myId;
    const isActing = p.id === state.hand.actingPlayerId && ['preflop', 'flop', 'turn', 'river'].includes(phase);
    const isBtn = state.hand.handNo > 0 && p.seat === state.hand.dealerSeat;
    const isSb = state.hand.handNo > 0 && p.id === state.hand.sbId;
    const isBb = state.hand.handNo > 0 && p.id === state.hand.bbId;
    const isAllIn = p.status === 'allin';
    const isFolded = p.status === 'folded';
    const isSitout = p.status === 'sitout';
    const isBusted = p.status === 'busted';

    const badges = [];
    if (isBtn) badges.push(`<span class="role-badge btn">庄</span>`);
    if (isSb) badges.push(`<span class="role-badge sb">小盲</span>`);
    if (isBb) badges.push(`<span class="role-badge bb">大盲</span>`);
    if (isAllIn) badges.push(`<span class="role-badge allin">全下</span>`);
    else if (p.isManaged && badges.length < 2) badges.push(`<span class="role-badge tag">托管</span>`);

    let statusText = '';
    if (isFolded) statusText = '已弃牌';
    else if (isSitout) statusText = '暂离';
    else if (isBusted) statusText = '待补码';
    else if (p.status === 'waiting' && activeStreetIdx >= 0) statusText = '下局加入';
    else if (isActing) statusText = '思考中…';

    const [bx, by] = getBetChipCoord(x, y);
    const showBet = p.betThisStreet > 0 && ['preflop', 'flop', 'turn', 'river'].includes(phase);

    return `
      <div class="seat-node ${isMe ? 'is-me' : ''} ${isActing ? 'is-acting' : ''} ${isFolded ? 'is-folded' : ''} ${isAllIn ? 'is-allin' : ''} ${isSitout ? 'is-sitout' : ''} ${isBusted ? 'is-busted' : ''}"
           style="left:${x}%;top:${y}%;" data-action="seat-tap" data-player-id="${esc(p.id)}">
        <div class="seat-card">
          ${badges.length > 0 ? `<div class="seat-badges">${badges.join('')}</div>` : ''}
          <div class="seat-name">${esc(p.name)}${isMe ? ' · 我' : ''}</div>
          <div class="seat-chips tabular">${formatNum(p.chips)}</div>
          ${statusText ? `<div class="seat-status-tag">${statusText}</div>` : ''}
        </div>
      </div>
      ${showBet ? `
        <div class="seat-bet-chip tabular" style="left:${bx}%;top:${by}%;">
          <span class="chip-dot"></span>${formatNum(p.betThisStreet)}
        </div>
      ` : ''}
    `;
  }).join('');

  return `
    ${renderTopBar({ state, netStatus, muted })}
    ${hostStale ? `
      <div class="stale-host-banner">
        <span>同步连接中断，点击恢复</span>
        <button class="mini-gold-btn" data-action="takeover-host">恢复同步</button>
      </div>
    ` : ''}

    <main class="table-stage">
      <div class="street-strip">
        <div class="street-steps">
          ${streets.map((st, idx) => `
            <span class="street-pill ${idx === activeStreetIdx ? 'active' : idx < activeStreetIdx ? 'passed' : ''}">${SHORT_STREET[st]}</span>
          `).join('')}
        </div>
        <div class="hand-no-tag tabular">${state.hand.handNo > 0 ? `第 ${state.hand.handNo} 手` : `${state.players.length}/9 人`}</div>
      </div>

      <div class="felt-wrapper">
        <div class="poker-table">
          <div class="table-watermark">♠ ♥ ♣ ♦</div>
          <div class="table-center">
            <div class="pot-glass-card ${canClaimPot ? 'is-claimable' : ''}" ${canClaimPot ? 'data-action="open-claim-modal" role="button" tabindex="0"' : ''}>
              <div class="pot-label">当前底池</div>
              <div class="pot-amount tabular">${formatNum(potTotal)}</div>
              ${canClaimPot ? `<div class="pot-claim-hint">点击收池</div>` : ''}
            </div>
            ${showSidePots ? `
              <div class="side-pots-row">
                ${sidePots.map((sp) => `<span class="side-pot-pill tabular">${esc(sp.label)} ${formatNum(sp.amount)}</span>`).join('')}
              </div>
            ` : ''}
            <div class="last-action-line">${esc(state.hand.lastActionText || '')}</div>
          </div>
        </div>
        ${seatsHtml}
      </div>
    </main>

    <footer class="action-dock">
      ${renderActionDock({ state, myId, uiState })}
    </footer>
  `;
}

function renderActionDock({ state, myId, uiState }) {
  const phase = state.hand.phase;
  const potTotal = state.players.reduce((s, p) => s + (p.betThisHand || 0), 0);

  if (phase === 'lobby' || phase === 'hand_over') {
    const eligibleCount = state.players.filter((p) => p.chips > 0 && p.status !== 'sitout').length;
    const res = state.hand.showdownResult;
    const banner = res ? `
      <div class="hand-over-banner">
        <div class="hand-over-title">第 ${res.handNo} 手结算 · 底池 ${formatNum(res.totalPot)}</div>
        <div class="hand-over-payout tabular">${res.payouts.map((x) => `${esc(x.name)} +${formatNum(x.amount)}`).join(' ｜ ')}</div>
      </div>
    ` : '';

    return `
      ${banner}
      <div class="dock-cta-row">
        ${state.players.length < 2 ? `
          <button class="dock-primary-btn" data-action="open-invite">${ICONS.qr}<span>邀请牌友入座 (${state.players.length}/9)</span></button>
        ` : eligibleCount < 2 ? `
          <button class="dock-primary-btn" data-action="open-settle-modal">${ICONS.plus}<span>有人筹码为 0，先补码开局</span></button>
        ` : `
          <button class="dock-primary-btn" data-action="start-hand">${phase === 'hand_over' ? '开始下一手' : '开始发牌'}</button>
        `}
        <button class="dock-secondary-btn" data-action="open-add-guest">托管</button>
      </div>
    `;
  }

  if (phase === 'showdown') {
    const pots = state.hand.pots || [];
    const me = state.players.find((p) => p.id === myId);
    const myEligibleAll = Boolean(me && pots.length > 0 && pots.every((p) => p.eligibleIds.includes(myId)));

    if (pots.length === 1) {
      return `
        <div class="dock-turn-hint" style="margin-bottom:9px;">
          <span><strong>摊牌结算</strong> · 自行判定胜负后收回筹码</span>
          <span class="tabular">底池 ${formatNum(pots[0].amount)}</span>
        </div>
        <div class="dock-cta-row">
          ${me ? `
            <button class="dock-primary-btn" data-action="quick-claim-self">我赢了 · 收回底池 (${formatNum(pots[0].amount)})</button>
          ` : ''}
          <button class="dock-secondary-btn" data-action="open-claim-modal">平分 / 指定</button>
        </div>
      `;
    }

    const sel = uiState.showdownWinners || {};
    const allChosen = pots.length > 0 && pots.every((p) => (sel[p.index] || []).length > 0);
    return `
      <div class="showdown-panel">
        <div class="dock-turn-hint" style="margin-bottom:10px;">
          <span><strong>摊牌分池</strong> · 可多选平分</span>
          ${myEligibleAll ? `<button class="mini-gold-btn" data-action="quick-claim-self">我全收 (${formatNum(potTotal)})</button>` : `<span class="raise-sub-note">零头归庄左近家</span>`}
        </div>
        ${pots.map((pot) => {
          const chosen = sel[pot.index] || [];
          return `
            <div class="showdown-pot-block">
              <div class="showdown-pot-title">
                <span>${esc(pot.label)}</span>
                <span class="tabular">${formatNum(pot.amount)} ${esc(state.config.unitLabel)}</span>
              </div>
              <div class="winner-chips-grid">
                ${pot.eligibleIds.map((pid) => {
                  const pl = state.players.find((x) => x.id === pid);
                  if (!pl) return '';
                  const isSel = chosen.includes(pid);
                  return `<button class="winner-select-btn ${isSel ? 'selected' : ''}" data-action="toggle-winner" data-pot-idx="${pot.index}" data-player-id="${esc(pid)}">${esc(pl.name)}</button>`;
                }).join('')}
              </div>
            </div>
          `;
        }).join('')}
      </div>
      <div class="dock-cta-row">
        <button class="dock-primary-btn" data-action="confirm-showdown" ${allChosen ? '' : 'disabled'}>确认分池</button>
        <button class="dock-secondary-btn" data-action="open-claim-modal">整池结算</button>
      </div>
    `;
  }

  const actingPlayer = state.players.find((p) => p.id === state.hand.actingPlayerId);
  if (!actingPlayer) return `<div class="dock-waiting-bar">正在同步牌局状态…</div>`;

  const isMyTurn = myId === actingPlayer.id;
  const isProxying = actingPlayer.isManaged || uiState.proxyForId === actingPlayer.id;
  const canControl = isMyTurn || isProxying;

  if (!canControl) {
    return `
      <div class="dock-waiting-row">
        <span class="dock-waiting-text">等待 <strong>${esc(actingPlayer.name)}</strong> 行动…</span>
        <div class="dock-waiting-btns">
          ${potTotal > 0 ? `<button class="small-btn gold" data-action="open-claim-modal">收池</button>` : ''}
          <button class="small-btn" data-action="enable-proxy" data-player-id="${esc(actingPlayer.id)}">代操作</button>
        </div>
      </div>
    `;
  }

  const legal = getLegalActions(state, actingPlayer.id);
  if (!legal) return `<div class="dock-waiting-bar">等待行动…</div>`;

  const raiseOpen = uiState.raiseOpen;
  const presets = getQuickRaisePresets(legal);
  const clampedTarget = Math.min(
    legal.maxRaiseTo,
    Math.max(legal.minRaiseTo, Math.round(uiState.raiseAmount || legal.minRaiseTo))
  );
  const isAllInVal = clampedTarget >= legal.maxRaiseTo;
  const raiseStep = Math.max(1, legal.bb >= 10 ? Math.floor(legal.bb / 2) : 1);

  return `
    ${raiseOpen && legal.canRaise ? `
      <div class="raise-drawer">
        <div class="raise-head">
          <div>
            <div class="raise-sub-note">${esc(actingPlayer.name)} 加注至</div>
            <div class="raise-target-val tabular" id="raise-val-display">${formatNum(clampedTarget)}${isAllInVal ? ' · 全下' : ''}</div>
          </div>
          <button class="small-btn" data-action="close-raise">收起</button>
        </div>
        <div class="raise-presets">
          ${presets.map((pr) => `
            <button class="preset-pill ${pr.isAllIn ? 'allin' : ''} ${clampedTarget === pr.val ? 'active' : ''}"
                    data-action="set-raise-preset" data-amount="${pr.val}">${esc(pr.label)}</button>
          `).join('')}
        </div>
        <div class="raise-slider-row">
          <button class="step-btn" data-action="step-raise" data-delta="-${raiseStep}">−</button>
          <input type="range" class="gold-slider" id="raise-slider"
                 min="${legal.minRaiseTo}" max="${legal.maxRaiseTo}" step="${raiseStep}"
                 value="${clampedTarget}">
          <button class="step-btn" data-action="step-raise" data-delta="${raiseStep}">+</button>
        </div>
      </div>
    ` : ''}

    <div class="dock-turn-hint">
      <span>${isMyTurn ? '<strong>轮到你行动</strong>' : `代操作 <strong>${esc(actingPlayer.name)}</strong>`}${actingPlayer.isManaged ? ' · 托管' : ''}</span>
      <span style="display:flex;align-items:center;gap:8px;">
        <span class="tabular">剩余 ${formatNum(actingPlayer.chips)}</span>
        ${potTotal > 0 ? `<button class="small-btn gold" data-action="open-claim-modal">收池</button>` : ''}
      </span>
    </div>

    <div class="action-row-3">
      <button class="act-btn fold" data-action="poker-act" data-act="fold">
        <span>弃牌</span>
      </button>

      ${legal.canCheck ? `
        <button class="act-btn check" data-action="poker-act" data-act="check">
          <span>过牌</span>
        </button>
      ` : `
        <button class="act-btn check" data-action="poker-act" data-act="call">
          <span>${legal.callIsAllIn ? '跟注全下' : '跟注'}</span>
          <span class="sub tabular">${formatNum(legal.callAmount)}</span>
        </button>
      `}

      ${!legal.canRaise ? `
        <button class="act-btn raise" disabled>
          <span>不可加注</span>
          <span class="sub">短码全下</span>
        </button>
      ` : raiseOpen ? `
        <button class="act-btn ${isAllInVal ? 'allin' : 'raise'}" data-action="confirm-raise">
          <span>${isAllInVal ? '全下' : (legal.currentBet === 0 ? '确认下注' : '确认加注')}</span>
          <span class="sub tabular">${formatNum(clampedTarget)}</span>
        </button>
      ` : `
        <button class="act-btn raise" data-action="open-raise">
          <span>${legal.currentBet === 0 ? '下注' : '加注'}</span>
          <span class="sub tabular">≥ ${formatNum(legal.minRaiseTo)}</span>
        </button>
      `}
    </div>
  `;
}

export function renderLedgerView({ state, myId, netStatus, muted, hostStale }) {
  const settling = Boolean(state.ledger?.settling);
  const summary = computeLedgerSummary(state.players, { useFinalChips: settling });
  const transfers = computeMinTransfers(summary.rows);
  const unit = state.config.unitLabel;

  return `
    ${renderTopBar({ state, netStatus, muted })}
    ${hostStale ? `
      <div class="stale-host-banner">
        <span>同步连接中断，点击恢复</span>
        <button class="mini-gold-btn" data-action="takeover-host">恢复同步</button>
      </div>
    ` : ''}

    <div class="ledger-scroll">
      <div class="ledger-summary-card">
        <div>
          <div class="ledger-stat-label">总买入 (${esc(unit)})</div>
          <div class="ledger-stat-val tabular">${formatNum(summary.totalIn)}</div>
        </div>
        <div>
          <div class="ledger-stat-label">${settling ? '已申报剩余' : '在座人数'}</div>
          <div class="ledger-stat-val tabular">${settling ? formatNum(summary.totalOut) : state.players.length}</div>
        </div>
        <div>
          <div class="ledger-stat-label">${settling ? '平账校验' : '单手买入'}</div>
          <div class="ledger-stat-val tabular ${settling ? (summary.isBalanced ? 'ok' : 'err') : ''}">
            ${settling ? (summary.isBalanced ? '已平' : formatSigned(summary.diff)) : formatNum(state.config.defaultBuyIn)}
          </div>
        </div>
      </div>

      <div class="dock-cta-row" style="margin-bottom:14px;">
        <button class="dock-primary-btn" data-action="toggle-settling">${settling ? '返回记账' : '终局结账'}</button>
        <button class="dock-secondary-btn" data-action="open-add-guest">添加牌友</button>
      </div>

      <div class="ledger-section-title">
        <span>${settling ? '请输入每人最终剩余筹码' : '牌友买入明细'}</span>
        ${settling ? `<span style="color:var(--ivory-dim);">自动计算最少转账</span>` : ''}
      </div>

      ${state.players.map((p) => {
        const isMe = p.id === myId;
        const finalVal = (p.finalChips === null || p.finalChips === undefined) ? '' : p.finalChips;
        const net = settling && finalVal !== '' ? Math.round(Number(finalVal) - p.totalBuyIn) : 0;
        return `
          <div class="ledger-player-card ${isMe ? 'is-me' : ''}">
            <div>
              <div class="lp-name-row">
                <span>${esc(p.name)}</span>
                ${isMe ? `<span class="role-badge bb">我</span>` : ''}
                ${p.isManaged ? `<span class="role-badge tag">托管</span>` : ''}
              </div>
              <div class="lp-sub tabular">买入 ${formatNum(p.totalBuyIn)} · ${p.buyInCount || 1} 手</div>
            </div>
            <div class="lp-right">
              ${settling ? `
                <input type="number" inputmode="numeric" class="final-input" data-action="final-chips-input"
                       data-player-id="${esc(p.id)}" value="${finalVal}" placeholder="剩余">
                ${finalVal !== '' ? `<span class="lp-net tabular ${net > 0 ? 'pos' : net < 0 ? 'neg' : ''}">${formatSigned(net)}</span>` : ''}
              ` : `
                <button class="rebuy-chip-btn" data-action="rebuy-player" data-player-id="${esc(p.id)}" data-amount="${state.config.defaultBuyIn}">+1 手</button>
                <button class="small-btn" data-action="open-custom-rebuy" data-player-id="${esc(p.id)}">调整</button>
              `}
            </div>
          </div>
        `;
      }).join('')}

      ${settling ? `
        <div class="ledger-section-title">
          <span>最少转账方案（${transfers.length} 笔）</span>
        </div>
        ${transfers.length === 0 ? `
          <div class="dock-waiting-bar" style="margin-bottom:10px;">全员持平，无需转账</div>
        ` : transfers.map((t) => `
          <div class="transfer-card">
            <div class="transfer-route">
              <span>${esc(t.fromName)}</span>
              <span class="transfer-arrow">→</span>
              <span>${esc(t.toName)}</span>
            </div>
            <div class="transfer-amt tabular">${formatNum(t.amount)} ${esc(unit)}</div>
          </div>
        `).join('')}
        <button class="btn-primary-full" data-action="copy-settlement">复制微信结算账单</button>
      ` : ''}

      <div class="ledger-section-title">
        <span>买入流水</span>
        <span style="color:var(--ivory-muted);">最近 ${(state.ledger?.log || []).length} 条</span>
      </div>
      <div class="audit-log-box">
        ${(state.ledger?.log || []).slice(0, 15).map((item) => {
          const dt = new Date(item.ts);
          const hh = String(dt.getHours()).padStart(2, '0');
          const mm = String(dt.getMinutes()).padStart(2, '0');
          return `
            <div class="audit-log-item">
              <span>${esc(item.text)}</span>
              <span class="audit-time tabular">${hh}:${mm}</span>
            </div>
          `;
        }).join('') || `<div class="audit-log-item"><span>暂无记录</span></div>`}
      </div>
    </div>
  `;
}

export function renderModalHtml(modal, { state, myId, brokerId, inviteDefaults, uiState }) {
  if (!modal) return '';

  const wrap = (title, bodyHtml) => `
    <div class="modal-backdrop" data-action="modal-backdrop-close">
      <div class="modal-sheet" role="dialog" aria-modal="true">
        <div class="modal-handle"></div>
        <div class="modal-head">
          <div class="modal-title">${title}</div>
          <button class="icon-btn" data-action="close-modal" aria-label="关闭">${ICONS.close}</button>
        </div>
        <div class="modal-body">${bodyHtml}</div>
      </div>
    </div>
  `;

  if (modal.type === 'claim' && state) {
    const potTotal = state.players.reduce((s, p) => s + (p.betThisHand || 0), 0);
    const me = state.players.find((p) => p.id === myId);
    const chosen = uiState?.claimWinners || [];
    const candidates = state.players.filter((p) => p.status !== 'sitout' || p.betThisHand > 0);
    return wrap('收回底池', `
      <div class="claim-pot-header">
        <div class="pot-label">当前总底池</div>
        <div class="claim-pot-num tabular">${formatNum(potTotal)} <span class="claim-pot-unit">${esc(state.config.unitLabel)}</span></div>
      </div>

      ${me ? `
        <button class="btn-primary-full" data-action="quick-claim-self">我赢了 · 收回全部底池 (${formatNum(potTotal)})</button>
      ` : ''}

      <div class="claim-divider">或选择其他赢家 / 多人平分</div>
      <div class="winner-chips-grid" style="justify-content:center;margin-bottom:14px;">
        ${candidates.map((p) => {
          const isSel = chosen.includes(p.id);
          return `<button class="winner-select-btn ${isSel ? 'selected' : ''}" data-action="toggle-claim-winner" data-player-id="${esc(p.id)}">${esc(p.name)}${p.id === myId ? ' · 我' : ''}</button>`;
        }).join('')}
      </div>

      <button class="btn-ghost-full" style="border-color:var(--gold-hair);color:var(--gold-bright);" data-action="confirm-claim-selected" ${chosen.length > 0 ? '' : 'disabled'}>
        确认分配底池${chosen.length > 1 ? `（${chosen.length} 人平分）` : ''}
      </button>
      <div class="claim-note">点错可随时点击顶部「撤回」恢复</div>
    `);
  }

  if (modal.type === 'create') {
    const mode = modal.mode || 'chips';
    return wrap('创建牌桌', `
      <form id="create-room-form">
        <div class="field-group">
          <label class="field-label">你的昵称</label>
          <input type="text" class="text-input" name="name" maxlength="14" value="${esc(modal.defaultName || '')}" placeholder="输入你的昵称" required>
        </div>
        <div class="field-group">
          <label class="field-label">牌桌模式</label>
          <div class="chip-toggle-row">
            <button type="button" class="chip-toggle-btn ${mode === 'chips' ? 'active' : ''}" data-action="pick-create-mode" data-mode="chips">虚拟筹码桌</button>
            <button type="button" class="chip-toggle-btn ${mode === 'ledger' ? 'active' : ''}" data-action="pick-create-mode" data-mode="ledger">极速记账</button>
          </div>
          <input type="hidden" name="mode" value="${mode}">
        </div>
        <div class="field-row-2">
          <div class="field-group">
            <label class="field-label">小盲</label>
            <input type="number" inputmode="numeric" class="text-input tabular" name="sb" value="10" min="1">
          </div>
          <div class="field-group">
            <label class="field-label">大盲</label>
            <input type="number" inputmode="numeric" class="text-input tabular" name="bb" value="20" min="2">
          </div>
        </div>
        <div class="field-row-2">
          <div class="field-group">
            <label class="field-label">初始买入（单手）</label>
            <input type="number" inputmode="numeric" class="text-input tabular" name="buyIn" value="2000" min="20">
          </div>
          <div class="field-group">
            <label class="field-label">单位名称</label>
            <input type="text" class="text-input" name="unit" value="筹码" maxlength="6">
          </div>
        </div>
        <div class="field-group">
          <div class="switch-row">
            <span>多人联机</span>
            <input type="checkbox" name="online" checked style="width:18px;height:18px;accent-color:var(--gold);">
          </div>
        </div>
        <button type="submit" class="btn-primary-full">立即开桌</button>
      </form>
    `);
  }

  if (modal.type === 'join') {
    const preCode = modal.roomCode || inviteDefaults?.roomCode || '';
    return wrap('加入房间', `
      <form id="join-room-form">
        <div class="field-group">
          <label class="field-label">6 位数字房间号</label>
          <input type="text" inputmode="numeric" class="text-input code-input" name="roomCode" maxlength="6" value="${esc(preCode)}" placeholder="输入 6 位数字" required autocomplete="off">
        </div>
        <div class="field-group">
          <label class="field-label">你的昵称</label>
          <input type="text" class="text-input" name="name" maxlength="14" value="${esc(modal.defaultName || '')}" placeholder="输入你的昵称" required>
        </div>
        <button type="submit" class="btn-primary-full">入座加入</button>
      </form>
    `);
  }

  if (modal.type === 'guide') {
    return wrap('牌型与规则', renderHandsGuideHtml(modal.tab || 'ranks'));
  }

  if (modal.type === 'invite' && state) {
    const inviteUrl = buildInviteUrl(state.roomCode, brokerId, state.roomKey);
    const qrSvg = state.online ? generateQrSvg(inviteUrl, { size: 204 }) : '';
    return wrap('邀请牌友入座', `
      <div class="qr-showcase">
        ${state.online ? `
          <div class="qr-frame">${qrSvg}</div>
          <div class="invite-code-big tabular">${esc(state.roomCode)}</div>
          <div class="invite-hint">微信或相机扫码入座</div>
          <button class="btn-primary-full" data-action="copy-invite-link" data-url="${esc(inviteUrl)}">复制邀请链接</button>
          <button class="btn-ghost-full" data-action="copy-room-code">复制房间号</button>
        ` : `
          <div class="invite-hint" style="margin:24px 0;">当前为单机同屏模式，可添加多位托管牌友轮流操作。</div>
          <button class="btn-primary-full" data-action="open-add-guest">添加托管牌友</button>
        `}
      </div>
    `);
  }

  if (modal.type === 'add_guest' && state) {
    return wrap('添加托管牌友', `
      <form id="add-guest-form">
        <div class="field-group">
          <label class="field-label">牌友昵称</label>
          <input type="text" class="text-input" name="name" maxlength="14" placeholder="输入牌友昵称" required>
        </div>
        <div class="field-group">
          <label class="field-label">初始买入</label>
          <input type="number" inputmode="numeric" class="text-input tabular" name="buyIn" value="${state.config.defaultBuyIn}" min="0">
        </div>
        <button type="submit" class="btn-primary-full">添加入座</button>
      </form>
    `);
  }

  if (modal.type === 'custom_rebuy' && state) {
    const p = state.players.find((x) => x.id === modal.playerId);
    if (!p) return '';
    return wrap(`调整筹码 · ${esc(p.name)}`, `
      <form id="custom-rebuy-form">
        <input type="hidden" name="targetId" value="${esc(p.id)}">
        <div class="field-group">
          <label class="field-label">当前筹码 ${formatNum(p.chips)} ｜ 累计买入 ${formatNum(p.totalBuyIn)}</label>
          <input type="number" inputmode="numeric" class="text-input tabular" name="delta" value="${state.config.defaultBuyIn}">
          <div class="invite-hint" style="text-align:left;margin-top:6px;">正数为补码，负数为扣减修正。</div>
        </div>
        <button type="submit" class="btn-primary-full">确认调整</button>
      </form>
    `);
  }

  if (modal.type === 'settle' && state) {
    const useFinal = state.mode === 'ledger' && Boolean(state.ledger?.settling);
    const summary = computeLedgerSummary(state.players, { useFinalChips: useFinal });
    const transfers = computeMinTransfers(summary.rows);
    const unit = state.config.unitLabel;

    return wrap('账本与结算清算', `
      <div class="ledger-summary-card" style="padding:14px;">
        <div>
          <div class="ledger-stat-label">总买入</div>
          <div class="ledger-stat-val tabular" style="font-size:17px;">${formatNum(summary.totalIn)}</div>
        </div>
        <div>
          <div class="ledger-stat-label">总筹码</div>
          <div class="ledger-stat-val tabular" style="font-size:17px;">${formatNum(summary.totalOut)}</div>
        </div>
        <div>
          <div class="ledger-stat-label">校验</div>
          <div class="ledger-stat-val ${summary.isBalanced ? 'ok' : 'err'}" style="font-size:16px;">${summary.isBalanced ? '已平' : formatSigned(summary.diff)}</div>
        </div>
      </div>

      ${summary.rows.map((r) => `
        <div class="settings-player-row">
          <div>
            <div style="font-size:14px;font-weight:600;">${esc(r.name)}</div>
            <div style="font-size:11px;color:var(--ivory-muted);" class="tabular">买入 ${formatNum(r.totalBuyIn)} (${r.buyInCount}手) · 剩余 ${formatNum(r.finalChips)}</div>
          </div>
          <div style="display:flex;align-items:center;gap:8px;">
            <span class="lp-net tabular ${r.net > 0 ? 'pos' : r.net < 0 ? 'neg' : ''}">${formatSigned(r.net)}</span>
            <button class="small-btn gold" data-action="rebuy-player" data-player-id="${esc(r.id)}" data-amount="${state.config.defaultBuyIn}">+补码</button>
          </div>
        </div>
      `).join('')}

      <div class="ledger-section-title" style="margin-top:16px;">
        <span>最少转账方案（${transfers.length} 笔）</span>
      </div>
      ${transfers.length === 0 ? `
        <div class="dock-waiting-bar">全员持平，无需转账</div>
      ` : transfers.map((t) => `
        <div class="transfer-card">
          <div class="transfer-route">
            <span>${esc(t.fromName)}</span>
            <span class="transfer-arrow">→</span>
            <span>${esc(t.toName)}</span>
          </div>
          <div class="transfer-amt tabular">${formatNum(t.amount)} ${esc(unit)}</div>
        </div>
      `).join('')}

      <button class="btn-primary-full" data-action="copy-settlement">复制微信结算账单</button>
    `);
  }

  if (modal.type === 'settings' && state) {
    return wrap('牌桌设置', `
      <form id="config-form">
        <div class="field-row-2">
          <div class="field-group">
            <label class="field-label">小盲</label>
            <input type="number" inputmode="numeric" class="text-input tabular" name="sb" value="${state.config.sb}" min="1">
          </div>
          <div class="field-group">
            <label class="field-label">大盲</label>
            <input type="number" inputmode="numeric" class="text-input tabular" name="bb" value="${state.config.bb}" min="1">
          </div>
        </div>
        <div class="field-row-2">
          <div class="field-group">
            <label class="field-label">前注</label>
            <input type="number" inputmode="numeric" class="text-input tabular" name="ante" value="${state.config.ante || 0}" min="0">
          </div>
          <div class="field-group">
            <label class="field-label">单手买入</label>
            <input type="number" inputmode="numeric" class="text-input tabular" name="defaultBuyIn" value="${state.config.defaultBuyIn}" min="1">
          </div>
        </div>
        <div class="switch-row">
          <span>大盲代付前注</span>
          <input type="checkbox" name="bbAnte" ${state.config.bbAnte ? 'checked' : ''} style="width:18px;height:18px;accent-color:var(--gold);">
        </div>
        <button type="submit" class="btn-primary-full">保存设置</button>
      </form>

      <div class="ledger-section-title"><span>席位管理 (${state.players.length}/9)</span></div>
      ${state.players.map((p) => `
        <div class="settings-player-row">
          <div>
            <span style="font-size:14px;">${esc(p.name)}</span>
            ${p.id === myId ? `<span class="role-badge bb" style="margin-left:5px;">我</span>` : ''}
            ${p.isManaged ? `<span class="role-badge tag" style="margin-left:5px;">托管</span>` : ''}
            <div style="font-size:11px;color:var(--ivory-muted);" class="tabular">筹码 ${formatNum(p.chips)} · 买入 ${formatNum(p.totalBuyIn)}</div>
          </div>
          <div style="display:flex;gap:5px;">
            <button class="small-btn gold" data-action="open-custom-rebuy" data-player-id="${esc(p.id)}">调整</button>
            <button class="small-btn" data-action="toggle-sitout" data-player-id="${esc(p.id)}">${p.status === 'sitout' ? '回归' : '暂离'}</button>
            ${state.players.length > 1 ? `<button class="small-btn danger" data-action="remove-player" data-player-id="${esc(p.id)}">移出</button>` : ''}
          </div>
        </div>
      `).join('')}

      <div style="margin-top:14px;">
        <button class="btn-ghost-full" data-action="switch-mode" data-mode="${state.mode === 'chips' ? 'ledger' : 'chips'}">
          切换至「${state.mode === 'chips' ? '极速记账' : '虚拟筹码桌'}」模式
        </button>
        <button class="btn-ghost-full" data-action="reset-table">重置牌桌筹码与战绩</button>
      </div>

      <button class="btn-danger-full" data-action="leave-room">返回首页</button>
    `);
  }

  return '';
}
