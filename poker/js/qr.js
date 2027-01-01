/**
 * Self-contained ISO/IEC 18004 QR Code Generator (Byte Mode, Versions 1-10, EC Level M)
 * Zero external dependencies. Renders crisp inline SVG.
 */

// GF(256) with primitive polynomial 0x11D
const EXP = new Uint8Array(512);
const LOG = new Uint8Array(256);
(() => {
  let x = 1;
  for (let i = 0; i < 255; i++) {
    EXP[i] = x;
    LOG[x] = i;
    x <<= 1;
    if (x & 0x100) x ^= 0x11d;
  }
  for (let i = 255; i < 512; i++) {
    EXP[i] = EXP[i - 255];
  }
})();

function gfMul(a, b) {
  if (a === 0 || b === 0) return 0;
  return EXP[LOG[a] + LOG[b]];
}

function rsGeneratorPoly(ecLen) {
  let poly = [1];
  for (let i = 0; i < ecLen; i++) {
    const next = new Array(poly.length + 1).fill(0);
    const factor = EXP[i];
    for (let j = 0; j < poly.length; j++) {
      next[j] ^= poly[j];
      next[j + 1] ^= gfMul(poly[j], factor);
    }
    poly = next;
  }
  return poly;
}

function rsComputeRemainder(data, ecLen) {
  const gen = rsGeneratorPoly(ecLen);
  const res = new Uint8Array(ecLen);
  for (let i = 0; i < data.length; i++) {
    const factor = data[i] ^ res[0];
    for (let j = 0; j < ecLen - 1; j++) {
      res[j] = res[j + 1];
    }
    res[ecLen - 1] = 0;
    for (let j = 0; j < ecLen; j++) {
      res[j] ^= gfMul(gen[j + 1], factor);
    }
  }
  return res;
}

// Level M specifications for Versions 1..10:
// [totalDataCodewords, ecCodewordsPerBlock, group1Blocks, group1Data, group2Blocks, group2Data]
const VERSION_M = [
  null,
  [16, 10, 1, 16, 0, 0],   // V1 (21x21)
  [28, 16, 1, 28, 0, 0],   // V2 (25x25)
  [44, 26, 1, 44, 0, 0],   // V3 (29x29)
  [64, 18, 2, 32, 0, 0],   // V4 (33x33)
  [86, 24, 2, 43, 0, 0],   // V5 (37x37)
  [108, 16, 4, 27, 0, 0],  // V6 (41x41)
  [124, 18, 4, 31, 0, 0],  // V7 (45x45)
  [154, 22, 2, 38, 2, 39], // V8 (49x49)
  [182, 22, 3, 36, 2, 37], // V9 (53x53)
  [216, 26, 4, 43, 1, 44]  // V10 (57x57)
];

const ALIGN_POS = [
  null,
  [],
  [6, 18],
  [6, 22],
  [6, 26],
  [6, 30],
  [6, 34],
  [6, 22, 38],
  [6, 24, 42],
  [6, 26, 46],
  [6, 28, 50]
];

function selectVersion(byteLen) {
  for (let v = 1; v <= 10; v++) {
    const countBits = v <= 9 ? 8 : 16;
    const totalBits = 4 + countBits + byteLen * 8;
    const capacityBits = VERSION_M[v][0] * 8;
    if (totalBits <= capacityBits) return v;
  }
  throw new Error('QR payload exceeds version 10 M capacity');
}

function encodeDataCodewords(bytes, version) {
  const [totalData] = VERSION_M[version];
  const bits = [];
  const pushBits = (val, len) => {
    for (let i = len - 1; i >= 0; i--) {
      bits.push((val >>> i) & 1);
    }
  };

  // Byte mode indicator: 0100
  pushBits(0b0100, 4);
  pushBits(bytes.length, version <= 9 ? 8 : 16);
  for (let i = 0; i < bytes.length; i++) {
    pushBits(bytes[i], 8);
  }

  const maxBits = totalData * 8;
  const termLen = Math.min(4, maxBits - bits.length);
  pushBits(0, termLen);
  while (bits.length % 8 !== 0) bits.push(0);

  const out = new Uint8Array(totalData);
  let idx = 0;
  for (let i = 0; i < bits.length; i += 8) {
    let b = 0;
    for (let j = 0; j < 8; j++) b = (b << 1) | bits[i + j];
    out[idx++] = b;
  }

  const pads = [0xec, 0x11];
  let p = 0;
  while (idx < totalData) {
    out[idx++] = pads[p & 1];
    p++;
  }
  return out;
}

function buildBlocksAndInterleave(dataBytes, version) {
  const [, ecPerBlock, g1Count, g1Len, g2Count, g2Len] = VERSION_M[version];
  const dataBlocks = [];
  const ecBlocks = [];
  let offset = 0;

  for (let i = 0; i < g1Count; i++) {
    const blk = dataBytes.slice(offset, offset + g1Len);
    offset += g1Len;
    dataBlocks.push(blk);
    ecBlocks.push(rsComputeRemainder(blk, ecPerBlock));
  }
  for (let i = 0; i < g2Count; i++) {
    const blk = dataBytes.slice(offset, offset + g2Len);
    offset += g2Len;
    dataBlocks.push(blk);
    ecBlocks.push(rsComputeRemainder(blk, ecPerBlock));
  }

  const maxDataLen = Math.max(g1Len, g2Len);
  const interleaved = [];
  for (let i = 0; i < maxDataLen; i++) {
    for (let b = 0; b < dataBlocks.length; b++) {
      if (i < dataBlocks[b].length) interleaved.push(dataBlocks[b][i]);
    }
  }
  for (let i = 0; i < ecPerBlock; i++) {
    for (let b = 0; b < ecBlocks.length; b++) {
      interleaved.push(ecBlocks[b][i]);
    }
  }

  return { interleaved: new Uint8Array(interleaved), dataBlocks, ecBlocks };
}

function computeFormatBits(ecLevelBits, mask) {
  // ecLevelBits: L=01, M=00, Q=11, H=10
  const data = (ecLevelBits << 3) | mask;
  let rem = data << 10;
  const gen = 0x537; // x^10 + x^8 + x^5 + x^4 + x^2 + x + 1
  for (let i = 14; i >= 10; i--) {
    if ((rem >>> i) & 1) {
      rem ^= gen << (i - 10);
    }
  }
  return ((data << 10) | rem) ^ 0x5412;
}

function computeVersionBits(version) {
  // Only required for version >= 7
  let rem = version << 12;
  const gen = 0x1f25; // x^12 + x^11 + x^10 + x^9 + x^8 + x^5 + x^2 + 1
  for (let i = 17; i >= 12; i--) {
    if ((rem >>> i) & 1) {
      rem ^= gen << (i - 12);
    }
  }
  return (version << 12) | rem;
}

function createEmptyMatrix(size) {
  return Array.from({ length: size }, () => new Uint8Array(size));
}

function createFunctionMask(size) {
  return Array.from({ length: size }, () => new Uint8Array(size));
}

function setFuncModule(matrix, isFunc, r, c, val) {
  if (r < 0 || c < 0 || r >= matrix.length || c >= matrix.length) return;
  matrix[r][c] = val ? 1 : 0;
  isFunc[r][c] = 1;
}

function drawFinder(matrix, isFunc, row, col) {
  for (let dr = -1; dr <= 7; dr++) {
    for (let dc = -1; dc <= 7; dc++) {
      const r = row + dr;
      const c = col + dc;
      if (r < 0 || c < 0 || r >= matrix.length || c >= matrix.length) continue;
      let dark = false;
      if (dr >= 0 && dr <= 6 && dc >= 0 && dc <= 6) {
        dark =
          dr === 0 || dr === 6 || dc === 0 || dc === 6 ||
          (dr >= 2 && dr <= 4 && dc >= 2 && dc <= 4);
      }
      setFuncModule(matrix, isFunc, r, c, dark ? 1 : 0);
    }
  }
}

function drawAlignment(matrix, isFunc, centerR, centerC) {
  for (let dr = -2; dr <= 2; dr++) {
    for (let dc = -2; dc <= 2; dc++) {
      const dist = Math.max(Math.abs(dr), Math.abs(dc));
      setFuncModule(matrix, isFunc, centerR + dr, centerC + dc, dist !== 1 ? 1 : 0);
    }
  }
}

function drawFormatBits(matrix, isFunc, mask) {
  // Level M = 0b00
  const bits = computeFormatBits(0b00, mask);
  const size = matrix.length;
  const getBit = (i) => (bits >>> i) & 1;

  // First copy (top-left)
  for (let i = 0; i <= 5; i++) setFuncModule(matrix, isFunc, i, 8, getBit(i));
  setFuncModule(matrix, isFunc, 7, 8, getBit(6));
  setFuncModule(matrix, isFunc, 8, 8, getBit(7));
  setFuncModule(matrix, isFunc, 8, 7, getBit(8));
  for (let i = 9; i < 15; i++) setFuncModule(matrix, isFunc, 8, 14 - i, getBit(i));

  // Second copy (top-right & bottom-left)
  for (let i = 0; i < 8; i++) setFuncModule(matrix, isFunc, 8, size - 1 - i, getBit(i));
  for (let i = 8; i < 15; i++) setFuncModule(matrix, isFunc, size - 15 + i, 8, getBit(i));

  // Dark module
  setFuncModule(matrix, isFunc, size - 8, 8, 1);
}

function drawVersionBits(matrix, isFunc, version) {
  if (version < 7) return;
  const bits = computeVersionBits(version);
  const size = matrix.length;
  for (let i = 0; i < 18; i++) {
    const bit = (bits >>> i) & 1;
    const a = size - 11 + (i % 3);
    const b = Math.floor(i / 3);
    setFuncModule(matrix, isFunc, a, b, bit);
    setFuncModule(matrix, isFunc, b, a, bit);
  }
}

function maskCondition(mask, r, c) {
  switch (mask) {
    case 0: return (r + c) % 2 === 0;
    case 1: return r % 2 === 0;
    case 2: return c % 3 === 0;
    case 3: return (r + c) % 3 === 0;
    case 4: return (Math.floor(r / 2) + Math.floor(c / 3)) % 2 === 0;
    case 5: return ((r * c) % 2) + ((r * c) % 3) === 0;
    case 6: return (((r * c) % 2) + ((r * c) % 3)) % 2 === 0;
    case 7: return (((r + c) % 2) + ((r * c) % 3)) % 2 === 0;
    default: return false;
  }
}

function penaltyScore(matrix) {
  const n = matrix.length;
  let score = 0;

  // N1: runs of 5+ same color in rows and columns
  const countLine = (getCell) => {
    for (let i = 0; i < n; i++) {
      let runColor = getCell(i, 0);
      let runLen = 1;
      for (let j = 1; j < n; j++) {
        const cur = getCell(i, j);
        if (cur === runColor) {
          runLen++;
        } else {
          if (runLen >= 5) score += 3 + (runLen - 5);
          runColor = cur;
          runLen = 1;
        }
      }
      if (runLen >= 5) score += 3 + (runLen - 5);
    }
  };
  countLine((r, c) => matrix[r][c]);
  countLine((c, r) => matrix[r][c]);

  // N2: 2x2 blocks
  for (let r = 0; r < n - 1; r++) {
    for (let c = 0; c < n - 1; c++) {
      const v = matrix[r][c];
      if (matrix[r][c + 1] === v && matrix[r + 1][c] === v && matrix[r + 1][c + 1] === v) {
        score += 3;
      }
    }
  }

  // N3: finder-like patterns 1:1:3:1:1 with 4 light on either side
  const checkPattern = (line) => {
    for (let i = 0; i <= n - 11; i++) {
      const p1 =
        line[i] === 1 && line[i + 1] === 0 && line[i + 2] === 1 && line[i + 3] === 1 &&
        line[i + 4] === 1 && line[i + 5] === 0 && line[i + 6] === 1 &&
        line[i + 7] === 0 && line[i + 8] === 0 && line[i + 9] === 0 && line[i + 10] === 0;
      const p2 =
        line[i] === 0 && line[i + 1] === 0 && line[i + 2] === 0 && line[i + 3] === 0 &&
        line[i + 4] === 1 && line[i + 5] === 0 && line[i + 6] === 1 &&
        line[i + 7] === 1 && line[i + 8] === 1 && line[i + 9] === 0 && line[i + 10] === 1;
      if (p1 || p2) score += 40;
    }
  };
  const colBuf = new Uint8Array(n);
  for (let r = 0; r < n; r++) checkPattern(matrix[r]);
  for (let c = 0; c < n; c++) {
    for (let r = 0; r < n; r++) colBuf[r] = matrix[r][c];
    checkPattern(colBuf);
  }

  // N4: balance of dark vs light
  let dark = 0;
  for (let r = 0; r < n; r++) {
    for (let c = 0; c < n; c++) dark += matrix[r][c];
  }
  const pct = (dark * 100) / (n * n);
  const k = Math.floor(Math.abs(pct - 50) / 5);
  score += k * 10;

  return score;
}

export function encodeQrMatrix(text) {
  const bytes = new TextEncoder().encode(String(text));
  const version = selectVersion(bytes.length);
  const size = 17 + version * 4;
  const dataBytes = encodeDataCodewords(bytes, version);
  const { interleaved, dataBlocks, ecBlocks } = buildBlocksAndInterleave(dataBytes, version);

  const base = createEmptyMatrix(size);
  const isFunc = createFunctionMask(size);

  // Finder patterns + separators
  drawFinder(base, isFunc, 0, 0);
  drawFinder(base, isFunc, 0, size - 7);
  drawFinder(base, isFunc, size - 7, 0);

  // Timing patterns
  for (let i = 8; i < size - 8; i++) {
    const bit = i % 2 === 0 ? 1 : 0;
    setFuncModule(base, isFunc, 6, i, bit);
    setFuncModule(base, isFunc, i, 6, bit);
  }

  // Alignment patterns
  const pos = ALIGN_POS[version];
  for (let i = 0; i < pos.length; i++) {
    for (let j = 0; j < pos.length; j++) {
      const r = pos[i];
      const c = pos[j];
      const isCorner =
        (i === 0 && j === 0) ||
        (i === 0 && j === pos.length - 1) ||
        (i === pos.length - 1 && j === 0);
      if (!isCorner) drawAlignment(base, isFunc, r, c);
    }
  }

  // Reserve format & version bit areas
  drawFormatBits(base, isFunc, 0);
  drawVersionBits(base, isFunc, version);

  // Place data bits in zig-zag order (right to left, 2 columns at a time)
  let bitIdx = 0;
  const totalBits = interleaved.length * 8;
  for (let right = size - 1; right >= 1; right -= 2) {
    if (right === 6) right = 5;
    for (let vert = 0; vert < size; vert++) {
      for (let j = 0; j < 2; j++) {
        const c = right - j;
        const upward = ((right + 1) & 2) === 0;
        const r = upward ? size - 1 - vert : vert;
        if (!isFunc[r][c] && bitIdx < totalBits) {
          const byte = interleaved[bitIdx >>> 3];
          const bit = (byte >>> (7 - (bitIdx & 7))) & 1;
          base[r][c] = bit;
          bitIdx++;
        }
      }
    }
  }

  // Choose best mask (0..7)
  let bestMask = 0;
  let bestScore = Infinity;
  let bestMatrix = null;

  for (let m = 0; m < 8; m++) {
    const candidate = base.map((row) => row.slice());
    for (let r = 0; r < size; r++) {
      for (let c = 0; c < size; c++) {
        if (!isFunc[r][c] && maskCondition(m, r, c)) {
          candidate[r][c] ^= 1;
        }
      }
    }
    drawFormatBits(candidate, isFunc, m);
    const sc = penaltyScore(candidate);
    if (sc < bestScore) {
      bestScore = sc;
      bestMask = m;
      bestMatrix = candidate;
    }
  }

  return { version, size, mask: bestMask, matrix: bestMatrix, dataBlocks, ecBlocks };
}

/**
 * Verifies Reed-Solomon syndrome equals 0 for every block in GF(256).
 */
export function verifyQrMatrix(text) {
  const result = encodeQrMatrix(text);
  const { dataBlocks, ecBlocks, version, size, mask } = result;
  let syndromesOk = true;
  for (let i = 0; i < dataBlocks.length; i++) {
    const combined = new Uint8Array(dataBlocks[i].length + ecBlocks[i].length);
    combined.set(dataBlocks[i], 0);
    combined.set(ecBlocks[i], dataBlocks[i].length);
    // Evaluate codeword polynomial at alpha^0 .. alpha^(ecLen-1)
    const ecLen = ecBlocks[i].length;
    for (let j = 0; j < ecLen; j++) {
      const root = EXP[j];
      let val = 0;
      for (let k = 0; k < combined.length; k++) {
        val = gfMul(val, root) ^ combined[k];
      }
      if (val !== 0) {
        syndromesOk = false;
        break;
      }
    }
  }
  return { ok: syndromesOk, version, size, mask, blockCount: dataBlocks.length };
}

export function generateQrSvg(text, options = {}) {
  const {
    size = 220,
    quietZone = 3,
    darkColor = '#111614',
    lightColor = '#F4F1EA'
  } = options;

  const qr = encodeQrMatrix(text);
  const total = qr.size + quietZone * 2;

  // Build compact horizontal run-length SVG path
  let pathData = '';
  for (let r = 0; r < qr.size; r++) {
    let c = 0;
    while (c < qr.size) {
      if (qr.matrix[r][c] === 1) {
        let len = 1;
        while (c + len < qr.size && qr.matrix[r][c + len] === 1) len++;
        pathData += `M${c + quietZone},${r + quietZone}h${len}v1h-${len}z`;
        c += len;
      } else {
        c++;
      }
    }
  }

  return `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${total} ${total}" width="${size}" height="${size}" shape-rendering="crispEdges" role="img" aria-label="房间邀请二维码"><rect width="${total}" height="${total}" fill="${lightColor}" rx="1.2"/><path d="${pathData}" fill="${darkColor}"/></svg>`;
}
