/**
 * Minimal, rock-solid pure-JS MQTT 3.1.1 over WebSocket client.
 * Zero external dependencies. Supports QoS 0 & 1, retain, keep-alive ping watchdog,
 * and concatenated/fragmented WebSocket frame buffering.
 */

const textEncoder = new TextEncoder();
const textDecoder = new TextDecoder();

function encodeVarLength(value) {
  const bytes = [];
  let x = value;
  do {
    let encoded = x % 128;
    x = Math.floor(x / 128);
    if (x > 0) encoded |= 0x80;
    bytes.push(encoded);
  } while (x > 0);
  return bytes;
}

function decodeVarLength(buf, offset) {
  let multiplier = 1;
  let value = 0;
  let i = offset;
  let byte;
  do {
    if (i >= buf.length) return null;
    byte = buf[i++];
    value += (byte & 0x7f) * multiplier;
    if (multiplier > 128 * 128 * 128) throw new Error('Malformed MQTT remaining length');
    multiplier *= 128;
  } while ((byte & 0x80) !== 0);
  return { value, nextOffset: i };
}

function encodeString(str) {
  const utf8 = textEncoder.encode(String(str));
  const out = new Uint8Array(2 + utf8.length);
  out[0] = (utf8.length >>> 8) & 0xff;
  out[1] = utf8.length & 0xff;
  out.set(utf8, 2);
  return out;
}

function concatBytes(arrays) {
  let total = 0;
  for (const a of arrays) total += a.length;
  const out = new Uint8Array(total);
  let pos = 0;
  for (const a of arrays) {
    out.set(a, pos);
    pos += a.length;
  }
  return out;
}

function buildPacket(headerByte, payloadParts) {
  const body = concatBytes(payloadParts);
  const rem = encodeVarLength(body.length);
  const packet = new Uint8Array(1 + rem.length + body.length);
  packet[0] = headerByte;
  packet.set(rem, 1);
  packet.set(body, 1 + rem.length);
  return packet;
}

export class MqttWsClient {
  constructor(url, { clientId, keepAlive = 25 } = {}) {
    this.url = url;
    this.clientId = clientId || `vp_${Math.random().toString(36).slice(2, 10)}`;
    this.keepAlive = keepAlive;
    this.ws = null;
    this.connected = false;
    this.closedManually = false;
    this.packetId = 1;
    this.readBuf = new Uint8Array(0);
    this.pingTimer = null;
    this.pongTimeout = null;
    this.onMessage = null;
    this.onClose = null;
    this.onError = null;
    this._subWaiters = new Map();
  }

  _nextPacketId() {
    this.packetId = (this.packetId % 65535) + 1;
    return this.packetId;
  }

  connect(timeoutMs = 4500) {
    return new Promise((resolve, reject) => {
      let settled = false;
      const done = (err) => {
        if (settled) return;
        settled = true;
        clearTimeout(timer);
        if (err) {
          this._cleanupSocket();
          reject(err);
        } else {
          this.connected = true;
          this._startPingLoop();
          resolve(this);
        }
      };

      const timer = setTimeout(() => done(new Error(`MQTT connect timeout: ${this.url}`)), timeoutMs);

      try {
        this.ws = new WebSocket(this.url, ['mqtt']);
        this.ws.binaryType = 'arraybuffer';
      } catch (err) {
        done(err);
        return;
      }

      this.ws.onopen = () => {
        try {
          const proto = encodeString('MQTT');
          const level = new Uint8Array([0x04]); // MQTT 3.1.1
          const flags = new Uint8Array([0x02]); // Clean session
          const ka = new Uint8Array([(this.keepAlive >>> 8) & 0xff, this.keepAlive & 0xff]);
          const cid = encodeString(this.clientId);
          this.ws.send(buildPacket(0x10, [proto, level, flags, ka, cid]));
        } catch (err) {
          done(err);
        }
      };

      this.ws.onmessage = (evt) => {
        const chunk = new Uint8Array(evt.data);
        this.readBuf = concatBytes([this.readBuf, chunk]);
        this._drainBuffer(done);
      };

      this.ws.onerror = (err) => {
        if (!settled) done(new Error(`WebSocket error: ${this.url}`));
        if (this.onError) this.onError(err);
      };

      this.ws.onclose = () => {
        const wasConnected = this.connected;
        this.connected = false;
        this._stopPingLoop();
        if (!settled) done(new Error(`WebSocket closed before CONNACK: ${this.url}`));
        if (wasConnected && !this.closedManually && this.onClose) {
          this.onClose();
        }
      };
    });
  }

  _drainBuffer(connectDone) {
    while (this.readBuf.length >= 2) {
      const header = this.readBuf[0];
      const packetType = header >>> 4;
      const flags = header & 0x0f;
      const rem = decodeVarLength(this.readBuf, 1);
      if (!rem) return;
      const totalLen = rem.nextOffset + rem.value;
      if (this.readBuf.length < totalLen) return;

      const body = this.readBuf.slice(rem.nextOffset, totalLen);
      this.readBuf = this.readBuf.slice(totalLen);

      if (packetType === 2) {
        // CONNACK
        const code = body[1];
        if (code === 0) connectDone(null);
        else connectDone(new Error(`MQTT CONNACK refused code=${code}`));
      } else if (packetType === 3) {
        // PUBLISH
        const qos = (flags >>> 1) & 0x03;
        const retained = (flags & 0x01) === 1;
        if (body.length < 2) continue;
        const topicLen = (body[0] << 8) | body[1];
        const topicStart = 2;
        const topicEnd = topicStart + topicLen;
        if (topicEnd > body.length) continue;
        const topic = textDecoder.decode(body.slice(topicStart, topicEnd));
        let payloadStart = topicEnd;
        let pid = null;
        if (qos > 0) {
          if (payloadStart + 2 > body.length) continue;
          pid = (body[payloadStart] << 8) | body[payloadStart + 1];
          payloadStart += 2;
          // Send PUBACK for QoS 1
          if (qos === 1 && this.ws && this.ws.readyState === WebSocket.OPEN) {
            this.ws.send(new Uint8Array([0x40, 0x02, (pid >>> 8) & 0xff, pid & 0xff]));
          }
        }
        const payload = textDecoder.decode(body.slice(payloadStart));
        if (this.onMessage) this.onMessage(topic, payload, { retained, qos });
      } else if (packetType === 9) {
        // SUBACK
        if (body.length >= 2) {
          const pid = (body[0] << 8) | body[1];
          const waiter = this._subWaiters.get(pid);
          if (waiter) {
            this._subWaiters.delete(pid);
            waiter();
          }
        }
      } else if (packetType === 13) {
        // PINGRESP
        clearTimeout(this.pongTimeout);
        this.pongTimeout = null;
      }
      // Packet type 4 (PUBACK) ignored gracefully
    }
  }

  _startPingLoop() {
    this._stopPingLoop();
    this.pingTimer = setInterval(() => {
      if (!this.ws || this.ws.readyState !== WebSocket.OPEN) return;
      try {
        this.ws.send(new Uint8Array([0xc0, 0x00])); // PINGREQ
        clearTimeout(this.pongTimeout);
        this.pongTimeout = setTimeout(() => {
          if (this.ws && this.ws.readyState === WebSocket.OPEN) {
            try { this.ws.close(); } catch (_) {}
          }
        }, 8000);
      } catch (_) {}
    }, 18000);
  }

  _stopPingLoop() {
    if (this.pingTimer) clearInterval(this.pingTimer);
    if (this.pongTimeout) clearTimeout(this.pongTimeout);
    this.pingTimer = null;
    this.pongTimeout = null;
  }

  subscribe(topic, qos = 0) {
    return new Promise((resolve, reject) => {
      if (!this.ws || this.ws.readyState !== WebSocket.OPEN) {
        reject(new Error('MQTT not connected'));
        return;
      }
      const pid = this._nextPacketId();
      const pidBytes = new Uint8Array([(pid >>> 8) & 0xff, pid & 0xff]);
      const topicBytes = encodeString(topic);
      const qosByte = new Uint8Array([qos & 0x03]);
      const timer = setTimeout(() => {
        this._subWaiters.delete(pid);
        resolve(); // Resolve softly after timeout so flaky brokers don't hang UI
      }, 3000);
      this._subWaiters.set(pid, () => {
        clearTimeout(timer);
        resolve();
      });
      this.ws.send(buildPacket(0x82, [pidBytes, topicBytes, qosByte]));
    });
  }

  publish(topic, payload, { qos = 0, retain = false } = {}) {
    if (!this.ws || this.ws.readyState !== WebSocket.OPEN) return false;
    const header = 0x30 | ((qos & 0x03) << 1) | (retain ? 0x01 : 0x00);
    const topicBytes = encodeString(topic);
    const payloadBytes = textEncoder.encode(typeof payload === 'string' ? payload : JSON.stringify(payload));
    const parts = [topicBytes];
    if (qos > 0) {
      const pid = this._nextPacketId();
      parts.push(new Uint8Array([(pid >>> 8) & 0xff, pid & 0xff]));
    }
    parts.push(payloadBytes);
    this.ws.send(buildPacket(header, parts));
    return true;
  }

  _cleanupSocket() {
    this._stopPingLoop();
    if (this.ws) {
      this.ws.onopen = null;
      this.ws.onmessage = null;
      this.ws.onerror = null;
      this.ws.onclose = null;
      try { this.ws.close(); } catch (_) {}
      this.ws = null;
    }
    this.connected = false;
  }

  close() {
    this.closedManually = true;
    try {
      if (this.ws && this.ws.readyState === WebSocket.OPEN) {
        this.ws.send(new Uint8Array([0xe0, 0x00])); // DISCONNECT
      }
    } catch (_) {}
    this._cleanupSocket();
  }
}
