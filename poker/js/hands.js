/**
 * 德州扑克十种标准牌型排行与核心比牌规则。
 */

export const HAND_RANKINGS = [
  {
    rank: 1,
    name: '皇家同花顺',
    prob: '0.000154%',
    combos: '4 种组合',
    cards: [
      { r: 'A', s: '♠', core: true },
      { r: 'K', s: '♠', core: true },
      { r: 'Q', s: '♠', core: true },
      { r: 'J', s: '♠', core: true },
      { r: '10', s: '♠', core: true }
    ],
    desc: '同花色的 10-J-Q-K-A，德扑绝对最大牌型。',
    tie: '花色不分大小，若同时出现则平分底池。'
  },
  {
    rank: 2,
    name: '同花顺',
    prob: '0.00139%',
    combos: '36 种组合',
    cards: [
      { r: '9', s: '♥', core: true },
      { r: '8', s: '♥', core: true },
      { r: '7', s: '♥', core: true },
      { r: '6', s: '♥', core: true },
      { r: '5', s: '♥', core: true }
    ],
    desc: '五张连续点数且花色完全相同的牌，A-2-3-4-5 为最小同花顺。',
    tie: '比较顺子中最大一张的点数，相同则平分底池。'
  },
  {
    rank: 3,
    name: '四条 · 金刚',
    prob: '0.0240%',
    combos: '624 种组合',
    cards: [
      { r: 'K', s: '♠', core: true },
      { r: 'K', s: '♥', core: true },
      { r: 'K', s: '♦', core: true },
      { r: 'K', s: '♣', core: true },
      { r: '9', s: '♠', core: false }
    ],
    desc: '四张相同点数的牌加任意一张单牌作为踢脚牌。',
    tie: '先比四条点数；若公牌出现相同四条，则比第五张踢脚牌。'
  },
  {
    rank: 4,
    name: '葫芦 · 满堂红',
    prob: '0.144%',
    combos: '3,744 种组合',
    cards: [
      { r: 'Q', s: '♠', core: true },
      { r: 'Q', s: '♥', core: true },
      { r: 'Q', s: '♦', core: true },
      { r: '8', s: '♣', core: true },
      { r: '8', s: '♠', core: true }
    ],
    desc: '三张相同点数加一对相同点数的组合。',
    tie: '先比三条部分点数；若相同，再比较对子部分点数。'
  },
  {
    rank: 5,
    name: '同花',
    prob: '0.197%',
    combos: '5,108 种组合',
    cards: [
      { r: 'A', s: '♦', core: true },
      { r: 'J', s: '♦', core: true },
      { r: '8', s: '♦', core: true },
      { r: '5', s: '♦', core: true },
      { r: '2', s: '♦', core: true }
    ],
    desc: '五张花色完全相同、但点数不连续的牌。',
    tie: '从最大牌开始逐张向下比点数，花色本身不分大小。'
  },
  {
    rank: 6,
    name: '顺子',
    prob: '0.392%',
    combos: '10,200 种组合',
    cards: [
      { r: '10', s: '♣', core: true },
      { r: '9', s: '♦', core: true },
      { r: '8', s: '♥', core: true },
      { r: '7', s: '♠', core: true },
      { r: '6', s: '♣', core: true }
    ],
    desc: '五张点数连续但花色不全相同的牌，A 可作最大或最小。',
    tie: '比较顺子中最大一张的点数；A-2-3-4-5 按 5 高算最小顺子。'
  },
  {
    rank: 7,
    name: '三条',
    prob: '2.11%',
    combos: '54,912 种组合',
    cards: [
      { r: 'J', s: '♠', core: true },
      { r: 'J', s: '♥', core: true },
      { r: 'J', s: '♦', core: true },
      { r: 'A', s: '♣', core: false },
      { r: '7', s: '♠', core: false }
    ],
    desc: '三张相同点数的牌加两张不同点数的单牌。',
    tie: '先比三条点数；相同则依次比较最大与第二大的踢脚牌。'
  },
  {
    rank: 8,
    name: '两对',
    prob: '4.75%',
    combos: '123,552 种组合',
    cards: [
      { r: 'A', s: '♠', core: true },
      { r: 'A', s: '♥', core: true },
      { r: '9', s: '♦', core: true },
      { r: '9', s: '♣', core: true },
      { r: 'K', s: '♠', core: false }
    ],
    desc: '两组不同点数的对子，外加一张踢脚牌。',
    tie: '先比大对，再比小对，最后比较第五张踢脚牌。'
  },
  {
    rank: 9,
    name: '一对',
    prob: '42.3%',
    combos: '1,098,240 种组合',
    cards: [
      { r: '10', s: '♠', core: true },
      { r: '10', s: '♥', core: true },
      { r: 'A', s: '♦', core: false },
      { r: 'K', s: '♣', core: false },
      { r: '6', s: '♠', core: false }
    ],
    desc: '一对相同点数的牌加三张不同点数的单牌。',
    tie: '先比对子点数；相同则按从大到小逐张比较三张踢脚牌。'
  },
  {
    rank: 10,
    name: '高牌',
    prob: '50.1%',
    combos: '1,302,540 种组合',
    cards: [
      { r: 'A', s: '♠', core: true },
      { r: 'Q', s: '♦', core: false },
      { r: '9', s: '♣', core: false },
      { r: '6', s: '♥', core: false },
      { r: '3', s: '♠', core: false }
    ],
    desc: '无法凑成以上任何牌型时，由五张单牌构成。',
    tie: '从最大牌开始逐张向下比较，A 为最大、2 为最小。'
  }
];

export const POKER_RULES = [
  {
    title: '7 选 5 最佳成牌原则',
    body: '每位玩家最终从 2 张底牌和 5 张公共牌中任选 5 张组成最大牌型，可用 2 张底牌、1 张底牌，也可全部使用 5 张公共牌，此时同牌型玩家平分底池。'
  },
  {
    title: '花色永远不分大小',
    body: '黑桃 ♠、红桃 ♥、方块 ♦、梅花 ♣ 地位完全平等。两手同等级同点数的牌不会因花色决胜，而是平分底池；无法整除的 1 个零头筹码归庄位左手边最近赢家。'
  },
  {
    title: '踢脚牌判定',
    body: '当双方主牌型相同时，例如都是一对 A，将剩余单牌从大到小逐张对比，直到凑满 5 张为止。五张点数完全一致则平分底池。'
  },
  {
    title: '主池与边池',
    body: '当短码玩家全下时，他只能赢得每位对手与之等额投入构成的主池；筹码更深的对手之间继续加注形成的额外筹码自动进入边池，各自独立摊牌结算。本程序会自动完成所有边池拆分。'
  },
  {
    title: '盲注与位置速览',
    body: '庄位拥有最后行动优势。两人单挑时庄位兼小盲位，翻牌前庄位先动，翻牌后大盲位先动；三人及以上时，翻牌前由大盲位左手边先动，翻牌后由庄位左手边存活玩家先动。'
  }
];

function isRedSuit(suit) {
  return suit === '♥' || suit === '♦';
}

export function renderHandsGuideHtml(activeTab = 'ranks') {
  const tabsHtml = `
    <div class="segmented-tabs" role="tablist">
      <button class="seg-tab ${activeTab === 'ranks' ? 'active' : ''}" data-guide-tab="ranks" role="tab">牌型排行</button>
      <button class="seg-tab ${activeTab === 'rules' ? 'active' : ''}" data-guide-tab="rules" role="tab">比牌规则</button>
    </div>
  `;

  if (activeTab === 'rules') {
    return `
      ${tabsHtml}
      <div class="guide-rules-list">
        ${POKER_RULES.map((item, idx) => `
          <div class="rule-card">
            <div class="rule-index">0${idx + 1}</div>
            <div class="rule-content">
              <div class="rule-title">${item.title}</div>
              <p class="rule-body">${item.body}</p>
            </div>
          </div>
        `).join('')}
        <div class="rule-footnote">
          <span class="gold-dot"></span>
          大小顺序：皇家同花顺 &gt; 同花顺 &gt; 四条 &gt; 葫芦 &gt; 同花 &gt; 顺子 &gt; 三条 &gt; 两对 &gt; 一对 &gt; 高牌。注意顺子无法首尾绕环连接，例如 Q-K-A-2-3 不算顺子。
        </div>
      </div>
    `;
  }

  return `
    ${tabsHtml}
    <p class="guide-lead">以下按由强到弱排列。金框标出核心牌，灰底牌为比较大小时的踢脚牌。</p>
    <div class="hands-list">
      ${HAND_RANKINGS.map((h) => `
        <article class="hand-card">
          <div class="hand-card-head">
            <div class="hand-rank-badge">${String(h.rank).padStart(2, '0')}</div>
            <div class="hand-title-group">
              <div class="hand-name">${h.name}</div>
            </div>
            <div class="hand-prob-group">
              <div class="hand-prob">${h.prob}</div>
              <div class="hand-combos">${h.combos}</div>
            </div>
          </div>
          <div class="mini-cards-row">
            ${h.cards.map((c) => `
              <div class="mini-card ${isRedSuit(c.s) ? 'is-red' : 'is-black'} ${c.core ? 'is-core' : 'is-kicker'}">
                <span class="mc-rank">${c.r}</span>
                <span class="mc-suit">${c.s}</span>
              </div>
            `).join('')}
          </div>
          <div class="hand-desc">${h.desc}</div>
          <div class="hand-tie">比牌：${h.tie}</div>
        </article>
      `).join('')}
    </div>
  `;
}
