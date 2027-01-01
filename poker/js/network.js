/**
 * Zero-backend room synchronization manager built on MQTT over WSS.
 * Provides:
 *   - Multi-broker failover (EMQX -> HiveMQ -> Mosquitto)
 *   - Authoritative Host state publishing (retained, stripped of private tokens/undo stack)
 *   - Client command dispatch with idempotent reqId & automatic retry
 *   - Mobile wake / network recovery & seamless Host takeover
 */

import { MqttWsClient } from './mqtt-client.js';
import { applyCommand, compactStateForNetwork, genId } from './engine.js';

export const BROKERS = [
  { id: 0, name: 'EMQX Global', url: 'wss://broker.emqx.io:8084/mqtt' },
  { id: 1, name: 'HiveMQ Cloud', url: 'wss://broker.hivemq.com:8884/mqtt' },
  { id: 2, name: 'Mosquitto', url: 'wss://test.mosquitto.org:8081/mqtt' }
];

const TOPIC_PREFIX = 'velvet-poker/v1';

export function buildInviteUrl(roomCode, brokerId = 0, roomKey = '') {
  const base = `${window.location.origin}${window.location.pathname}`;
  const params = new URLSearchParams();
  params.set('r', String(roomCode).toUpperCase());
  params.set('b', String(brokerId));
  if (roomKey) params.set('k', roomKey);
  return `${base}?${params.toString()}`;
}

export class RoomNetwork {
  constructor({
    onState,
    onStatus,
    onToast,
    onEvent
  } = {}) {
    this.onState = onState || (() => {});
    this.onStatus = onStatus || (() => {});
    this.onToast = onToast || (() => {});
    this.onEvent = onEvent || (() => {});

    this.client = null;
    this.brokerId = 0;
    this.roomCode = null;
    this.roomKey = '';
    this.role = 'solo'; // 'host' | 'guest' | 'solo'
    this.playerId = null;
    this.playerToken = null;
    this.tokenMap = {}; // Host-only: playerId -> secret token
    this.status = 'offline'; // 'offline' | 'connecting' | 'online' | 'reconnecting'
    this.state = null;

    this.heartbeatTimer = null;
    this.reconnectTimer = null;
    this.pendingRetryTimers = new Map();
    this._boundOnline = () => this._handleWake();
    this._boundVis = () => {
      if (document.visibilityState === 'visible') this._handleWake();
    };
    window.addEventListener('online', this._boundOnline);
    document.addEventListener('visibilitychange', this._boundVis);
  }

  _topics(code = this.roomCode) {
    return {
      state: `${TOPIC_PREFIX}/${code}/state`,
      cmd: `${TOPIC_PREFIX}/${code}/cmd`
    };
  }

  _setStatus(status, detail = '') {
    this.status = status;
    this.onStatus(status, { brokerId: this.brokerId, brokerName: BROKERS[this.brokerId]?.name || '', detail });
  }

  async _connectWithFailover(preferredBrokerId = 0) {
    const order = [
      preferredBrokerId,
      ...BROKERS.map((b) => b.id).filter((id) => id !== preferredBrokerId)
    ];

    let lastErr = null;
    for (const id of order) {
      const broker = BROKERS[id];
      if (!broker) continue;
      try {
        const cid = `vp_${this.roomCode}_${this.role[0]}_${Math.random().toString(36).slice(2, 7)}`;
        const client = new MqttWsClient(broker.url, { clientId: cid, keepAlive: 25 });
        await client.connect(4200);
        this.brokerId = id;
        return client;
      } catch (err) {
        lastErr = err;
      }
    }
    throw lastErr || new Error('所有实时通道暂不可用');
  }

  async startHost(initialState, { playerId, playerToken, preferredBrokerId = 0 } = {}) {
    this.disconnect();
    this.role = 'host';
    this.roomCode = initialState.roomCode;
    this.roomKey = initialState.roomKey;
    this.playerId = playerId;
    this.playerToken = playerToken;
    this.state = initialState;
    this.tokenMap = {};
    if (playerId && playerToken) this.tokenMap[playerId] = playerToken;

    if (!initialState.online) {
      this.role = 'solo';
      this._setStatus('offline', '单机同屏模式');
      this.onState(this.state);
      return { ok: true, brokerId: 0 };
    }

    this._setStatus('connecting', '正在连接实时牌桌...');
    try {
      const client = await this._connectWithFailover(preferredBrokerId);
      this.client = client;
      this._attachSocketHandlers(client);
      const topics = this._topics();
      await client.subscribe(topics.cmd, 0);
      this._publishState(this.state);
      this._startHeartbeat();
      this._setStatus('online');
      return { ok: true, brokerId: this.brokerId };
    } catch (err) {
      this._setStatus('offline', '连接失败，已切换本地兜底');
      this.onToast('联机通道暂不可用，可先单机使用或稍后重试', 'warn');
      this._scheduleReconnect(5000);
      return { ok: false, error: err?.message };
    }
  }

  async joinGuest(roomCode, {
    brokerId = null,
    roomKey = '',
    playerId,
    playerToken,
    playerName,
    buyIn
  } = {}) {
    this.disconnect();
    this.role = 'guest';
    this.roomCode = String(roomCode).toUpperCase().slice(0, 6);
    this.roomKey = roomKey || '';
    this.playerId = playerId;
    this.playerToken = playerToken;
    this.state = null;

    this._setStatus('connecting', '正在寻找房间...');

    const probeOrder = brokerId !== null && brokerId !== undefined && Number.isInteger(Number(brokerId))
      ? [Number(brokerId)]
      : BROKERS.map((b) => b.id);

    let foundClient = null;
    let foundState = null;

    for (const bid of probeOrder) {
      try {
        const client = await this._connectSingle(bid);
        const state = await this._waitForInitialState(client, this.roomCode, 2800);
        if (state) {
          this.brokerId = bid;
          foundClient = client;
          foundState = state;
          break;
        }
        // If broker explicitly specified, keep this client even if state arrives slightly later
        if (probeOrder.length === 1) {
          this.brokerId = bid;
          foundClient = client;
          break;
        }
        client.close();
      } catch (_) {}
    }

    if (!foundClient) {
      this._setStatus('offline', '未找到该房间或网络超时');
      return { ok: false, error: `未找到房间 ${this.roomCode}，请核对房间号或确认牌桌在线` };
    }

    this.client = foundClient;
    this._attachSocketHandlers(foundClient);

    if (foundState) {
      this.state = foundState;
      this.roomKey = foundState.roomKey || this.roomKey;
      this.onState(foundState);
    }
    this._setStatus('online');

    // Automatically send JOIN if player not yet seated
    if (playerName) {
      this.sendCommand({
        type: 'JOIN',
        playerId,
        token: playerToken,
        name: playerName,
        buyIn
      });
    }

    return { ok: true, state: foundState, brokerId: this.brokerId };
  }

  async _connectSingle(brokerId) {
    const broker = BROKERS[brokerId];
    if (!broker) throw new Error('Invalid broker');
    const cid = `vp_${this.roomCode}_g_${Math.random().toString(36).slice(2, 7)}`;
    const client = new MqttWsClient(broker.url, { clientId: cid, keepAlive: 25 });
    await client.connect(4000);
    return client;
  }

  _waitForInitialState(client, roomCode, timeoutMs = 2800) {
    return new Promise((resolve) => {
      const topic = this._topics(roomCode).state;
      let done = false;
      const finish = (val) => {
        if (done) return;
        done = true;
        clearTimeout(timer);
        resolve(val);
      };
      const timer = setTimeout(() => finish(null), timeoutMs);

      client.onMessage = (t, payload) => {
        if (t !== topic || !payload) return;
        try {
          const parsed = JSON.parse(payload);
          if (parsed && parsed.roomCode === roomCode) {
            finish(parsed);
          }
        } catch (_) {}
      };
      client.subscribe(topic, 0).catch(() => finish(null));
    });
  }

  _attachSocketHandlers(client) {
    const topics = this._topics();
    client.onMessage = (topic, payload) => {
      if (!payload) return;
      let msg;
      try {
        msg = JSON.parse(payload);
      } catch (_) {
        return;
      }

      if (this.role === 'host' && topic === topics.cmd) {
        this._handleIncomingCommand(msg);
      } else if (this.role === 'guest' && topic === topics.state) {
        this._handleIncomingState(msg);
      }
    };

    client.onClose = () => {
      if (this.role === 'solo') return;
      this._setStatus('reconnecting', '连接中断，自动重连中...');
      this._scheduleReconnect(1600);
    };
  }

  _handleIncomingState(incoming) {
    if (!incoming || incoming.roomCode !== this.roomCode) return;
    const prevRev = this.state?.rev || 0;
    const prevEpoch = this.state?.hostEpoch || 0;
    const incEpoch = incoming.hostEpoch || 0;
    const incRev = incoming.rev || 0;

    if (incEpoch < prevEpoch) return;
    if (incEpoch === prevEpoch && incRev < prevRev) return;

    // Clear retry timers for acknowledged reqIds
    if (Array.isArray(incoming.recentReqIds)) {
      for (const reqId of incoming.recentReqIds) {
        const t = this.pendingRetryTimers.get(reqId);
        if (t) {
          clearTimeout(t);
          this.pendingRetryTimers.delete(reqId);
        }
      }
    }

    const prevTurnId = this.state?.hand?.actingPlayerId;
    const prevPhase = this.state?.hand?.phase;
    this.state = incoming;
    if (incoming.roomKey) this.roomKey = incoming.roomKey;
    this.onState(incoming);

    if (incoming.hand?.actingPlayerId === this.playerId && prevTurnId !== this.playerId &&
        ['preflop', 'flop', 'turn', 'river'].includes(incoming.hand.phase)) {
      this.onEvent('my_turn');
    } else if (incoming.hand?.phase === 'hand_over' && prevPhase !== 'hand_over') {
      this.onEvent('win');
    }
  }

  _handleIncomingCommand(cmd) {
    if (!cmd || !cmd.type) return;
    if (this.roomKey && cmd.roomKey && cmd.roomKey !== this.roomKey) return;

    // Verify or register token for JOIN
    const actorId = cmd.actorId || cmd.playerId;
    if (cmd.type === 'JOIN') {
      const existing = this.state.players.find((p) => p.id === actorId);
      if (existing) {
        const knownToken = this.tokenMap[actorId];
        if (knownToken && cmd.token && knownToken !== cmd.token) return;
      } else if (cmd.token) {
        this.tokenMap[actorId] = cmd.token;
      }
    } else {
      const knownToken = this.tokenMap[actorId];
      if (knownToken && cmd.token !== knownToken) return;
      if (!knownToken && cmd.token) this.tokenMap[actorId] = cmd.token;
    }

    const isHostAuth = actorId === this.state.hostId && cmd.token === this.playerToken;
    const res = applyCommand(this.state, cmd, { isHostAuth, actorId });
    if (res.ok && !res.duplicate) {
      this.state = res.state;
      this.onState(this.state);
      this._publishState(this.state);
      if (res.event) this.onEvent(res.event);
    }
  }

  _publishState(state) {
    if (!this.client || !this.client.connected || this.role !== 'host') return;
    const compact = compactStateForNetwork(state);
    this.client.publish(this._topics().state, JSON.stringify(compact), { qos: 0, retain: true });
  }

  sendCommand(rawCmd) {
    if (!this.state && rawCmd.type !== 'JOIN') return { ok: false, error: '尚未连接到牌桌' };

    const cmd = {
      ...rawCmd,
      reqId: rawCmd.reqId || genId('req'),
      actorId: this.playerId,
      token: this.playerToken,
      roomKey: this.roomKey
    };

    if (this.role === 'host' || this.role === 'solo') {
      const res = applyCommand(this.state, cmd, { isHostAuth: true, actorId: this.playerId });
      if (!res.ok) {
        this.onToast(res.error || '操作无效', 'error');
        return res;
      }
      this.state = res.state;
      this.onState(this.state);
      if (this.role === 'host') this._publishState(this.state);
      if (res.event) this.onEvent(res.event);
      return res;
    }

    // Guest dispatches command to Host via MQTT
    if (!this.client || !this.client.connected) {
      this.onToast('网络重连中，请稍候再试', 'warn');
      this._handleWake();
      return { ok: false, error: '网络重连中' };
    }

    const topic = this._topics().cmd;
    const payload = JSON.stringify(cmd);
    this.client.publish(topic, payload, { qos: 0, retain: false });

    // Single automatic retry if Host state hasn't acknowledged reqId after 1.8s
    const timer = setTimeout(() => {
      this.pendingRetryTimers.delete(cmd.reqId);
      if (this.client && this.client.connected && this.role === 'guest') {
        this.client.publish(topic, payload, { qos: 0, retain: false });
      }
    }, 1800);
    this.pendingRetryTimers.set(cmd.reqId, timer);

    return { ok: true, pending: true };
  }

  /**
   * Seamless Host takeover if previous Host dropped for > 16s.
   */
  takeoverHost() {
    if (!this.state || this.role !== 'guest') return { ok: false };
    const res = applyCommand(this.state, {
      type: 'TAKEOVER_HOST',
      newHostId: this.playerId
    }, { isHostAuth: true, actorId: this.playerId });
    if (!res.ok) return res;

    this.role = 'host';
    this.tokenMap[this.playerId] = this.playerToken;
    this.state = res.state;
    this.onState(this.state);

    if (this.client && this.client.connected) {
      this.client.subscribe(this._topics().cmd, 0).catch(() => {});
      this._publishState(this.state);
      this._startHeartbeat();
    }
    this.onToast('已恢复牌桌同步', 'ok');
    return { ok: true };
  }

  _startHeartbeat() {
    this._stopHeartbeat();
    this.heartbeatTimer = setInterval(() => {
      if (this.role !== 'host' || !this.state || !this.client || !this.client.connected) return;
      this.state = {
        ...this.state,
        hostHeartbeat: Date.now()
      };
      this._publishState(this.state);
    }, 8000);
  }

  _stopHeartbeat() {
    if (this.heartbeatTimer) {
      clearInterval(this.heartbeatTimer);
      this.heartbeatTimer = null;
    }
  }

  _scheduleReconnect(delayMs = 2000) {
    if (this.reconnectTimer || this.role === 'solo' || !this.roomCode) return;
    this.reconnectTimer = setTimeout(async () => {
      this.reconnectTimer = null;
      await this._reconnectNow();
    }, delayMs);
  }

  _handleWake() {
    if (this.role === 'solo' || !this.roomCode) return;
    if (!this.client || !this.client.connected) {
      this._reconnectNow();
    }
  }

  async _reconnectNow() {
    if (this.role === 'solo' || !this.roomCode) return;
    if (this.client && this.client.connected) return;
    this._setStatus('reconnecting', '正在重新连接...');
    try {
      const client = await this._connectSingle(this.brokerId);
      this.client = client;
      this._attachSocketHandlers(client);
      const topics = this._topics();
      if (this.role === 'host') {
        await client.subscribe(topics.cmd, 0);
        if (this.state) this._publishState(this.state);
        this._startHeartbeat();
      } else {
        await client.subscribe(topics.state, 0);
      }
      this._setStatus('online');
    } catch (_) {
      this._scheduleReconnect(4000);
    }
  }

  isHostStale() {
    if (!this.state || this.role !== 'guest') return false;
    const hb = Number(this.state.hostHeartbeat) || 0;
    return hb > 0 && (Date.now() - hb) > 16000;
  }

  disconnect() {
    this._stopHeartbeat();
    if (this.reconnectTimer) {
      clearTimeout(this.reconnectTimer);
      this.reconnectTimer = null;
    }
    for (const t of this.pendingRetryTimers.values()) clearTimeout(t);
    this.pendingRetryTimers.clear();
    if (this.client) {
      this.client.close();
      this.client = null;
    }
    this.role = 'solo';
    this.roomCode = null;
  }

  destroy() {
    this.disconnect();
    window.removeEventListener('online', this._boundOnline);
    document.removeEventListener('visibilitychange', this._boundVis);
  }
}
