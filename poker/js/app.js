/**
 * Application controller for VELVET · 黑曜德扑.
 * Connects pure poker engine, MQTT network layer, luxury UI renderer,
 * localStorage session persistence, deep-link QR joins, and Web Audio FX.
 */

import {
  createRoomState,
  genId,
  getLegalActions
} from './engine.js';
import { computeLedgerSummary, computeMinTransfers, formatNum, formatSettlementText } from './settlement.js';
import { buildInviteUrl, RoomNetwork } from './network.js';
import { SoundFX } from './audio.js';
import { renderHomeScreen, renderLedgerView, renderModalHtml, renderVirtualTable } from './ui.js';

const STORAGE_KEY = 'velvet-poker-session-v1';
const NAME_KEY = 'velvet-poker-nickname-v1';

class VelvetPokerApp {
  constructor() {
    this.appEl = document.getElementById('app');
    this.modalEl = document.getElementById('modal-root');
    this.toastEl = document.getElementById('toast-root');

    this.state = null;
    this.myId = null;
    this.myToken = null;
    this.netStatus = 'offline';
    this.brokerId = 0;
    this.modal = null;
    this.inviteDefaults = null;
    this.savedSession = this._loadSession();

    this.uiState = {
      raiseOpen: false,
      raiseAmount: 0,
      lastActingKey: null,
      showdownWinners: {},
      claimWinners: [],
      proxyForId: null
    };

    this.net = new RoomNetwork({
      onState: (nextState) => this._onStateUpdate(nextState),
      onStatus: (status, info) => {
        this.netStatus = status;
        if (info?.brokerId !== undefined) this.brokerId = info.brokerId;
        this.render();
      },
      onToast: (msg, type) => this.toast(msg, type),
      onEvent: (evt) => this._playEventSound(evt)
    });

    this._bindEvents();
    this._registerServiceWorker();
    this._checkDeepLink();
    this.render();

    // Periodic refresh solely to detect stale host (>16s) when guest
    setInterval(() => {
      if (this.state && this.net.role === 'guest' && this.net.isHostStale()) {
        this.render();
      }
    }, 5000);
  }

  _registerServiceWorker() {
    if ('serviceWorker' in navigator && (location.protocol === 'https:' || location.hostname === 'localhost' || location.hostname === '127.0.0.1')) {
      navigator.serviceWorker.register('./sw.js').catch(() => {});
    }
  }

  _getSavedName() {
    try { return localStorage.getItem(NAME_KEY) || ''; } catch (_) { return ''; }
  }

  _saveName(name) {
    try { localStorage.setItem(NAME_KEY, String(name || '').trim()); } catch (_) {}
  }

  _loadSession() {
    try {
      const raw = localStorage.getItem(STORAGE_KEY);
      if (!raw) return null;
      const data = JSON.parse(raw);
      return data && data.state && data.playerId ? data : null;
    } catch (_) {
      return null;
    }
  }

  _persistSession() {
    if (!this.state || !this.myId) return;
    try {
      const payload = {
        state: this.state,
        role: this.net.role,
        brokerId: this.brokerId,
        playerId: this.myId,
        playerToken: this.myToken,
        playerName: this.state.players.find((p) => p.id === this.myId)?.name || this._getSavedName()
      };
      localStorage.setItem(STORAGE_KEY, JSON.stringify(payload));
      this.savedSession = payload;
    } catch (_) {}
  }

  _clearSession() {
    try { localStorage.removeItem(STORAGE_KEY); } catch (_) {}
    this.savedSession = null;
  }

  _checkDeepLink() {
    const params = new URLSearchParams(window.location.search);
    const r = params.get('r');
    const b = params.get('b');
    const k = params.get('k');
    if (r && /^[A-Za-z0-9]{4,8}$/.test(r)) {
      this.inviteDefaults = {
        roomCode: r.toUpperCase(),
        brokerId: b !== null ? Number(b) : null,
        roomKey: k || ''
      };
      this.modal = {
        type: 'join',
        roomCode: r.toUpperCase(),
        defaultName: this._getSavedName()
      };
      // Clean URL query after reading so refresh doesn't re-prompt endlessly
      if (window.history?.replaceState) {
        window.history.replaceState({}, '', window.location.pathname);
      }
    }
  }

  _playEventSound(evt) {
    if (evt === 'chip') SoundFX.chip();
    else if (evt === 'check') SoundFX.check();
    else if (evt === 'fold') SoundFX.fold();
    else if (evt === 'win') SoundFX.win();
    else if (evt === 'turn' || evt === 'my_turn') SoundFX.turn();
    else if (evt === 'click' || evt === 'join') SoundFX.click();
  }

  _onStateUpdate(nextState) {
    const prevPhase = this.state?.hand?.phase;
    this.state = nextState;

    // Reset raise drawer & temporary proxy only when acting player or street changes
    const actingKey = `${nextState.hand.handNo}_${nextState.hand.phase}_${nextState.hand.actingPlayerId}`;
    if (actingKey !== this.uiState.lastActingKey) {
      this.uiState.lastActingKey = actingKey;
      this.uiState.raiseOpen = false;
      this.uiState.proxyForId = null;
      const legal = getLegalActions(nextState, nextState.hand.actingPlayerId);
      this.uiState.raiseAmount = legal ? legal.minRaiseTo : 0;
    }

    // Reset showdown selections when entering showdown
    if (nextState.hand.phase === 'showdown' && prevPhase !== 'showdown') {
      this.uiState.showdownWinners = {};
    }

    this._persistSession();

    // Preserve active numeric input focus during background state heartbeats
    const active = document.activeElement;
    if (active && active.matches('[data-action="final-chips-input"]')) {
      return;
    }
    this.render();
  }

  toast(message, type = 'info') {
    const el = document.createElement('div');
    el.className = `toast-item ${type}`;
    el.textContent = message;
    this.toastEl.appendChild(el);
    setTimeout(() => {
      el.style.opacity = '0';
      el.style.transition = 'opacity 0.2s ease';
      setTimeout(() => el.remove(), 220);
    }, 2400);
  }

  async _copyText(text, successMsg = '已复制到剪贴板') {
    try {
      if (navigator.clipboard && window.isSecureContext) {
        await navigator.clipboard.writeText(text);
      } else {
        const ta = document.createElement('textarea');
        ta.value = text;
        ta.style.position = 'fixed';
        ta.style.opacity = '0';
        document.body.appendChild(ta);
        ta.focus();
        ta.select();
        document.execCommand('copy');
        ta.remove();
      }
      this.toast(successMsg, 'ok');
    } catch (_) {
      this.toast('复制失败，请手动长按复制', 'warn');
    }
  }

  isHost() {
    if (!this.state) return false;
    return this.net.role === 'host' || this.net.role === 'solo' || this.state.hostId === this.myId;
  }

  render() {
    if (!this.state) {
      this.appEl.innerHTML = renderHomeScreen({
        savedSession: this.savedSession,
        muted: SoundFX.isMuted()
      });
    } else if (this.state.mode === 'ledger') {
      this.appEl.innerHTML = renderLedgerView({
        state: this.state,
        myId: this.myId,
        isHost: this.isHost(),
        netStatus: this.netStatus,
        muted: SoundFX.isMuted(),
        hostStale: this.net.isHostStale()
      });
    } else {
      this.appEl.innerHTML = renderVirtualTable({
        state: this.state,
        myId: this.myId,
        isHost: this.isHost(),
        netStatus: this.netStatus,
        muted: SoundFX.isMuted(),
        hostStale: this.net.isHostStale(),
        uiState: this.uiState
      });
    }

    const modalHtml = renderModalHtml(this.modal, {
      state: this.state,
      myId: this.myId,
      brokerId: this.brokerId,
      inviteDefaults: this.inviteDefaults,
      uiState: this.uiState
    });
    this.modalEl.innerHTML = modalHtml;
    this.modalEl.classList.toggle('open', Boolean(modalHtml));
  }

  async _handleCreateSubmit(form) {
    const fd = new FormData(form);
    const name = String(fd.get('name') || '房主').trim();
    const mode = String(fd.get('mode') || 'chips');
    const sb = Math.max(1, Number(fd.get('sb')) || 10);
    const bb = Math.max(sb, Number(fd.get('bb')) || sb * 2);
    const buyIn = Math.max(bb * 10, Number(fd.get('buyIn')) || 2000);
    const unitLabel = String(fd.get('unit') || '筹码').trim() || '筹码';
    const online = fd.get('online') === 'on';

    this._saveName(name);
    this.myId = genId('p');
    this.myToken = genId('t');

    const initial = createRoomState({
      mode,
      online,
      hostName: name,
      hostId: this.myId,
      hostToken: this.myToken,
      sb,
      bb,
      defaultBuyIn: buyIn,
      unitLabel
    });

    this.modal = null;
    this.state = initial;
    this.render();
    SoundFX.click();

    await this.net.startHost(initial, {
      playerId: this.myId,
      playerToken: this.myToken,
      preferredBrokerId: 0
    });
    this._persistSession();
    this.render();
    if (online) this.toast(`已创建房间 ${initial.roomCode}`, 'ok');
    else this.toast('已进入单机同屏桌', 'ok');
  }

  async _handleJoinSubmit(form) {
    const fd = new FormData(form);
    const code = String(fd.get('roomCode') || '').trim().toUpperCase();
    const name = String(fd.get('name') || '牌友').trim();
    if (code.length < 4) {
      this.toast('请输入正确的 6 位房间号', 'warn');
      return;
    }

    this._saveName(name);
    this.myId = genId('p');
    this.myToken = genId('t');
    this.toast(`正在加入房间 ${code}…`, 'info');

    const brokerId = (this.inviteDefaults && this.inviteDefaults.roomCode === code)
      ? this.inviteDefaults.brokerId
      : null;
    const roomKey = (this.inviteDefaults && this.inviteDefaults.roomCode === code)
      ? this.inviteDefaults.roomKey
      : '';

    const res = await this.net.joinGuest(code, {
      brokerId,
      roomKey,
      playerId: this.myId,
      playerToken: this.myToken,
      playerName: name
    });

    if (!res.ok) {
      this.toast(res.error || '加入失败，请检查房间号', 'error');
      return;
    }

    this.modal = null;
    this.inviteDefaults = null;
    SoundFX.turn();
    this.toast(`已入座房间 ${code}`, 'ok');
    this.render();
  }

  async _resumeSavedSession() {
    const sess = this.savedSession;
    if (!sess) return;
    this.myId = sess.playerId;
    this.myToken = sess.playerToken;
    this.brokerId = sess.brokerId || 0;
    this.state = sess.state;
    this.render();

    if (sess.role === 'guest' && sess.state.online) {
      await this.net.joinGuest(sess.state.roomCode, {
        brokerId: this.brokerId,
        roomKey: sess.state.roomKey,
        playerId: this.myId,
        playerToken: this.myToken,
        playerName: sess.playerName
      });
    } else {
      await this.net.startHost(sess.state, {
        playerId: this.myId,
        playerToken: this.myToken,
        preferredBrokerId: this.brokerId
      });
    }
    this.toast('已恢复上次牌局', 'ok');
  }

  _updateRaiseDisplay(val) {
    if (!this.state) return;
    const legal = getLegalActions(this.state, this.state.hand.actingPlayerId);
    if (!legal) return;
    const clamped = Math.min(legal.maxRaiseTo, Math.max(legal.minRaiseTo, Math.round(val)));
    this.uiState.raiseAmount = clamped;
    const display = document.getElementById('raise-val-display');
    const slider = document.getElementById('raise-slider');
    const confirmBtn = document.querySelector('[data-action="confirm-raise"]');
    const isAllIn = clamped >= legal.maxRaiseTo;
    if (display) display.textContent = `${formatNum(clamped)}${isAllIn ? ' · 全下' : ''}`;
    if (slider && Number(slider.value) !== clamped) slider.value = clamped;
    if (confirmBtn) {
      confirmBtn.classList.toggle('allin', isAllIn);
      confirmBtn.classList.toggle('raise', !isAllIn);
      confirmBtn.innerHTML = `<span>${isAllIn ? '全下' : (legal.currentBet === 0 ? '确认下注' : '确认加注')}</span><span class="sub tabular">${formatNum(clamped)}</span>`;
    }
    document.querySelectorAll('.preset-pill').forEach((btn) => {
      btn.classList.toggle('active', Number(btn.dataset.amount) === clamped);
    });
  }

  _bindEvents() {
    // Global click delegation
    document.addEventListener('click', (e) => {
      const target = e.target.closest('[data-action]');
      if (!target) return;
      const action = target.dataset.action;

      if (action === 'modal-backdrop-close') {
        if (e.target === target) {
          this.modal = null;
          this.render();
        }
        return;
      }

      if (action === 'close-modal') {
        this.modal = null;
        this.render();
        return;
      }

      if (action === 'toggle-mute') {
        const muted = SoundFX.toggleMute();
        this.toast(muted ? '已静音' : '已开启拟真音效', 'info');
        this.render();
        return;
      }

      if (action === 'open-create-modal') {
        SoundFX.click();
        this.modal = {
          type: 'create',
          mode: target.dataset.mode || 'chips',
          defaultName: this._getSavedName()
        };
        this.render();
        return;
      }

      if (action === 'pick-create-mode') {
        if (this.modal?.type === 'create') {
          this.modal.mode = target.dataset.mode;
          this.render();
        }
        return;
      }

      if (action === 'open-join-modal') {
        SoundFX.click();
        this.modal = { type: 'join', defaultName: this._getSavedName() };
        this.render();
        return;
      }

      if (action === 'open-guide') {
        SoundFX.click();
        this.modal = { type: 'guide', tab: target.dataset.tab || 'ranks' };
        this.render();
        return;
      }

      if (action === 'resume-session') {
        SoundFX.click();
        this._resumeSavedSession();
        return;
      }

      if (action === 'clear-session') {
        this._clearSession();
        this.render();
        return;
      }

      if (action === 'open-claim-modal') {
        SoundFX.click();
        this.uiState.claimWinners = [];
        this.modal = { type: 'claim' };
        this.render();
        return;
      }

      if (action === 'quick-claim-self') {
        this.uiState.raiseOpen = false;
        this.modal = null;
        this.net.sendCommand({
          type: 'CLAIM_POT',
          winnerIds: [this.myId]
        });
        return;
      }

      if (action === 'toggle-claim-winner') {
        const pid = target.dataset.playerId;
        const cur = this.uiState.claimWinners || [];
        this.uiState.claimWinners = cur.includes(pid)
          ? cur.filter((x) => x !== pid)
          : [...cur, pid];
        SoundFX.click();
        this.render();
        return;
      }

      if (action === 'confirm-claim-selected') {
        const ids = this.uiState.claimWinners || [];
        if (ids.length === 0) return;
        this.uiState.raiseOpen = false;
        this.uiState.claimWinners = [];
        this.modal = null;
        this.net.sendCommand({
          type: 'CLAIM_POT',
          winnerIds: ids
        });
        return;
      }

      if (action === 'enable-proxy') {
        this.uiState.proxyForId = target.dataset.playerId || null;
        SoundFX.click();
        this.render();
        return;
      }

      if (action === 'open-invite') {
        SoundFX.click();
        this.modal = { type: 'invite' };
        this.render();
        return;
      }

      if (action === 'open-add-guest') {
        SoundFX.click();
        this.modal = { type: 'add_guest' };
        this.render();
        return;
      }

      if (action === 'open-settle-modal') {
        SoundFX.click();
        this.modal = { type: 'settle' };
        this.render();
        return;
      }

      if (action === 'open-settings') {
        SoundFX.click();
        this.modal = { type: 'settings' };
        this.render();
        return;
      }

      if (action === 'open-custom-rebuy') {
        this.modal = { type: 'custom_rebuy', playerId: target.dataset.playerId };
        this.render();
        return;
      }

      if (action === 'copy-invite-link') {
        const url = target.dataset.url || buildInviteUrl(this.state.roomCode, this.brokerId, this.state.roomKey);
        this._copyText(url, '邀请链接已复制，可直接发微信群');
        return;
      }

      if (action === 'copy-room-code') {
        this._copyText(this.state.roomCode, `房间号 ${this.state.roomCode} 已复制`);
        return;
      }

      if (action === 'copy-settlement') {
        const useFinal = this.state.mode === 'ledger' && Boolean(this.state.ledger?.settling);
        const summary = computeLedgerSummary(this.state.players, { useFinalChips: useFinal });
        const transfers = computeMinTransfers(summary.rows);
        const txt = formatSettlementText(this.state, summary, transfers);
        this._copyText(txt, '结算账单已复制，可发微信群对账');
        return;
      }

      if (action === 'start-hand') {
        this.net.sendCommand({ type: 'START_HAND' });
        return;
      }

      if (action === 'undo') {
        this.net.sendCommand({ type: 'UNDO' });
        return;
      }

      if (action === 'takeover-host') {
        this.net.takeoverHost();
        this.render();
        return;
      }

      if (action === 'open-raise') {
        const legal = getLegalActions(this.state, this.state.hand.actingPlayerId);
        if (legal && legal.canRaise) {
          this.uiState.raiseOpen = true;
          this.uiState.raiseAmount = legal.minRaiseTo;
          SoundFX.click();
          this.render();
        }
        return;
      }

      if (action === 'close-raise') {
        this.uiState.raiseOpen = false;
        this.render();
        return;
      }

      if (action === 'set-raise-preset') {
        const val = Number(target.dataset.amount);
        this._updateRaiseDisplay(val);
        SoundFX.click();
        return;
      }

      if (action === 'step-raise') {
        const delta = Number(target.dataset.delta) || 0;
        this._updateRaiseDisplay((this.uiState.raiseAmount || 0) + delta);
        return;
      }

      if (action === 'confirm-raise') {
        const legal = getLegalActions(this.state, this.state.hand.actingPlayerId);
        if (!legal) return;
        const val = Math.min(legal.maxRaiseTo, Math.max(legal.minRaiseTo, Math.round(this.uiState.raiseAmount || legal.minRaiseTo)));
        this.uiState.raiseOpen = false;
        this.net.sendCommand({
          type: 'ACTION',
          action: val >= legal.maxRaiseTo ? 'allin' : 'raise',
          amount: val,
          proxy: this.uiState.proxyForId === legal.playerId
        });
        return;
      }

      if (action === 'poker-act') {
        const act = target.dataset.act;
        if (act === 'fold') {
          const legal = getLegalActions(this.state, this.state.hand.actingPlayerId);
          if (legal?.canCheck && !window.confirm('当前可以免费过牌，确定要弃牌吗？')) {
            return;
          }
        }
        this.uiState.raiseOpen = false;
        this.net.sendCommand({
          type: 'ACTION',
          action: act,
          proxy: this.uiState.proxyForId === this.state.hand.actingPlayerId
        });
        return;
      }

      if (action === 'toggle-winner') {
        const potIdx = Number(target.dataset.potIdx);
        const pid = target.dataset.playerId;
        const cur = this.uiState.showdownWinners[potIdx] || [];
        this.uiState.showdownWinners[potIdx] = cur.includes(pid)
          ? cur.filter((x) => x !== pid)
          : [...cur, pid];
        SoundFX.click();
        this.render();
        return;
      }

      if (action === 'confirm-showdown') {
        this.net.sendCommand({
          type: 'RESOLVE_SHOWDOWN',
          winnersByPot: this.uiState.showdownWinners
        });
        return;
      }

      if (action === 'rebuy-player' || action === 'self-rebuy') {
        const targetId = target.dataset.playerId || this.myId;
        const amount = Number(target.dataset.amount) || this.state.config.defaultBuyIn;
        this.net.sendCommand({ type: 'REBUY', targetId, amount });
        return;
      }

      if (action === 'toggle-settling') {
        this.net.sendCommand({ type: 'TOGGLE_SETTLING', settling: !this.state.ledger?.settling });
        return;
      }

      if (action === 'toggle-sitout') {
        this.net.sendCommand({ type: 'TOGGLE_SITOUT', targetId: target.dataset.playerId });
        return;
      }

      if (action === 'remove-player') {
        if (window.confirm('确定将此玩家移出牌桌吗？')) {
          this.net.sendCommand({ type: 'REMOVE_PLAYER', targetId: target.dataset.playerId });
        }
        return;
      }

      if (action === 'switch-mode') {
        this.net.sendCommand({ type: 'SWITCH_MODE', mode: target.dataset.mode });
        this.modal = null;
        this.render();
        return;
      }

      if (action === 'reset-table') {
        if (window.confirm('重置后所有玩家将恢复初始筹码并清空战绩流水，确定吗？')) {
          this.net.sendCommand({ type: 'RESET_TABLE' });
          this.modal = null;
          this.render();
        }
        return;
      }

      if (action === 'leave-room') {
        this.net.disconnect();
        this.state = null;
        this.modal = null;
        this.render();
        return;
      }

      if (action === 'seat-tap') {
        const pid = target.dataset.playerId;
        if (pid) {
          this.modal = { type: 'custom_rebuy', playerId: pid };
          this.render();
        }
      }
    });

    // Guide tab switcher (separate selector for crisp UX)
    document.addEventListener('click', (e) => {
      const tabBtn = e.target.closest('[data-guide-tab]');
      if (!tabBtn || !this.modal || this.modal.type !== 'guide') return;
      this.modal.tab = tabBtn.dataset.guideTab;
      SoundFX.click();
      this.render();
    });

    // Slider & final chip input delegation
    document.addEventListener('input', (e) => {
      if (e.target.id === 'raise-slider') {
        this._updateRaiseDisplay(Number(e.target.value));
      }
    });

    document.addEventListener('change', (e) => {
      if (e.target.matches('[data-action="final-chips-input"]')) {
        const pid = e.target.dataset.playerId;
        const val = Math.max(0, Math.round(Number(e.target.value) || 0));
        this.net.sendCommand({ type: 'SET_FINAL_CHIPS', targetId: pid, amount: val });
      }
    });

    // Form submissions
    document.addEventListener('submit', (e) => {
      if (e.target.id === 'create-room-form') {
        e.preventDefault();
        this._handleCreateSubmit(e.target);
      } else if (e.target.id === 'join-room-form') {
        e.preventDefault();
        this._handleJoinSubmit(e.target);
      } else if (e.target.id === 'add-guest-form') {
        e.preventDefault();
        const fd = new FormData(e.target);
        this.net.sendCommand({
          type: 'ADD_GUEST',
          name: String(fd.get('name') || '').trim(),
          buyIn: Number(fd.get('buyIn')) || this.state.config.defaultBuyIn
        });
        this.modal = null;
        this.render();
      } else if (e.target.id === 'custom-rebuy-form') {
        e.preventDefault();
        const fd = new FormData(e.target);
        const delta = Math.round(Number(fd.get('delta')) || 0);
        if (delta !== 0) {
          this.net.sendCommand({
            type: 'ADJUST_BUYIN',
            targetId: String(fd.get('targetId')),
            delta
          });
        }
        this.modal = null;
        this.render();
      } else if (e.target.id === 'config-form') {
        e.preventDefault();
        const fd = new FormData(e.target);
        this.net.sendCommand({
          type: 'UPDATE_CONFIG',
          sb: Number(fd.get('sb')) || 10,
          bb: Number(fd.get('bb')) || 20,
          ante: Number(fd.get('ante')) || 0,
          defaultBuyIn: Number(fd.get('defaultBuyIn')) || 2000,
          bbAnte: fd.get('bbAnte') === 'on',
          allowSelfRebuy: fd.get('allowSelfRebuy') === 'on'
        });
        this.modal = null;
        this.toast('牌桌设置已更新', 'ok');
        this.render();
      }
    });
  }
}

window.addEventListener('DOMContentLoaded', () => {
  window.__velvetPoker = new VelvetPokerApp();
});
