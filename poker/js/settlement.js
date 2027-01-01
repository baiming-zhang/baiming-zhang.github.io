/**
 * Ledger P&L summary, minimum-transfer settlement optimizer & WeChat report formatter.
 */

export function formatNum(n) {
  const num = Number(n) || 0;
  return Math.round(num).toLocaleString('en-US');
}

export function formatSigned(n) {
  const num = Math.round(Number(n) || 0);
  if (num > 0) return `+${num.toLocaleString('en-US')}`;
  if (num < 0) return `-${Math.abs(num).toLocaleString('en-US')}`;
  return '0';
}

export function computeLedgerSummary(players, options = {}) {
  const useFinalChips = options.useFinalChips !== undefined
    ? options.useFinalChips
    : false;

  const rows = players.map((p) => {
    const totalBuyIn = Math.round(Number(p.totalBuyIn) || 0);
    const hasExplicitFinal = p.finalChips !== null && p.finalChips !== undefined && p.finalChips !== '';
    const finalChips = useFinalChips
      ? (hasExplicitFinal ? Math.round(Number(p.finalChips) || 0) : totalBuyIn)
      : Math.round((Number(p.chips) || 0) + (Number(p.betThisHand) || 0));
    const net = finalChips - totalBuyIn;
    return {
      id: p.id,
      name: p.name,
      seat: p.seat,
      buyInCount: p.buyInCount || 1,
      totalBuyIn,
      finalChips,
      hasExplicitFinal,
      net
    };
  });

  rows.sort((a, b) => b.net - a.net || b.finalChips - a.finalChips);

  const totalIn = rows.reduce((s, r) => s + r.totalBuyIn, 0);
  const totalOut = rows.reduce((s, r) => s + r.finalChips, 0);
  const diff = totalOut - totalIn;

  return {
    rows,
    totalIn,
    totalOut,
    diff,
    isBalanced: diff === 0
  };
}

/**
 * Computes minimum-count transfer instructions to settle all net balances.
 * Strategy:
 *   1. Match exact offsetting debtor/creditor pairs first (eliminates 2 entries with 1 transfer).
 *   2. Greedily match largest remaining debtor with largest remaining creditor.
 */
export function computeMinTransfers(summaryRows) {
  const debtors = [];
  const creditors = [];

  for (const r of summaryRows) {
    const net = Math.round(Number(r.net) || 0);
    if (net < 0) {
      debtors.push({ id: r.id, name: r.name, amount: -net });
    } else if (net > 0) {
      creditors.push({ id: r.id, name: r.name, amount: net });
    }
  }

  const transfers = [];

  // Pass 1: exact matches
  for (let i = 0; i < debtors.length; i++) {
    if (debtors[i].amount === 0) continue;
    for (let j = 0; j < creditors.length; j++) {
      if (creditors[j].amount === 0) continue;
      if (debtors[i].amount === creditors[j].amount) {
        transfers.push({
          fromId: debtors[i].id,
          fromName: debtors[i].name,
          toId: creditors[j].id,
          toName: creditors[j].name,
          amount: debtors[i].amount
        });
        debtors[i].amount = 0;
        creditors[j].amount = 0;
        break;
      }
    }
  }

  // Pass 2: greedy largest-to-largest matching
  let guard = 0;
  while (guard++ < 100) {
    const activeD = debtors.filter((d) => d.amount > 0).sort((a, b) => b.amount - a.amount);
    const activeC = creditors.filter((c) => c.amount > 0).sort((a, b) => b.amount - a.amount);
    if (activeD.length === 0 || activeC.length === 0) break;

    const d = activeD[0];
    const c = activeC[0];
    const amt = Math.min(d.amount, c.amount);
    transfers.push({
      fromId: d.id,
      fromName: d.name,
      toId: c.id,
      toName: c.name,
      amount: amt
    });
    d.amount -= amt;
    c.amount -= amt;
  }

  return transfers;
}

export function formatSettlementText(state, summary, transfers) {
  const modeLabel = state.mode === 'chips' ? '虚拟筹码桌' : '极速记账桌';
  const unit = state.config?.unitLabel || '分';
  const dateStr = new Date().toLocaleDateString('zh-CN', {
    year: 'numeric',
    month: '2-digit',
    day: '2-digit'
  });

  const lines = [
    `【德州扑克结算单】`,
    `房间：${state.roomCode} ｜ ${modeLabel} ｜ ${dateStr}`,
    `总买入：${formatNum(summary.totalIn)} ${unit} ｜ 总回收：${formatNum(summary.totalOut)} ${unit}${summary.isBalanced ? '（账目已平）' : `（差额 ${formatSigned(summary.diff)}）`}`,
    `————————————`,
    `盈亏排行：`
  ];

  summary.rows.forEach((r, idx) => {
    lines.push(`${idx + 1}. ${r.name}：${formatSigned(r.net)} ${unit}（买入 ${formatNum(r.totalBuyIn)} / 剩余 ${formatNum(r.finalChips)}，${r.buyInCount}手）`);
  });

  lines.push(`————————————`);
  if (transfers.length === 0) {
    lines.push(`无需转账，全员持平。`);
  } else {
    lines.push(`最少转账方案（共 ${transfers.length} 笔）：`);
    transfers.forEach((t, idx) => {
      lines.push(`${idx + 1}. ${t.fromName} → ${t.toName}：${formatNum(t.amount)} ${unit}`);
    });
  }

  return lines.join('\n');
}
