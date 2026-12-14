"""The hall, built as the C decoder builds it: a mono impulse response from a
room record (FORMAT.md, "Room"), quantised to integers.

Normals are numpy's Generator(PCG64).normal draw for draw: PCG64's XSL-RR
stream and the 256-layer ziggurat, its tables made by Marsaglia and Tsang's
recipe with dmath (they match numpy's printed tables to ~1e-11, so draws do
too). Filters are float32 second-order sections in transposed direct form II,
sample by sample. Everything else is IEEE double, in a fixed order."""
import numpy as np
import dmath

M128 = (1 << 128) - 1
PCG_MULT = (0x2360ED051FC65DA4 << 64) | 0x4385DF649FCCF645

def zig_tables():
    m1 = 2.0 ** 52
    dn = tn = 3.6541528853610088; vn = 4.92867323399e-3
    q = vn / dmath.exp(-.5 * dn * dn)
    k = [0] * 256; w = [0.0] * 256; f = [0.0] * 256
    k[0] = int((dn / q) * m1); k[1] = 0
    w[0] = q / m1; w[255] = dn / m1
    f[0] = 1.0; f[255] = dmath.exp(-.5 * dn * dn)
    for i in range(254, 0, -1):
        dn = dmath.sqrt(-2. * dmath.log(vn / dn + dmath.exp(-.5 * dn * dn)))
        k[i + 1] = int((dn / tn) * m1); tn = dn
        f[i] = dmath.exp(-.5 * dn * dn); w[i] = dn / m1
    return k, w, f

ZK, ZW, ZF = zig_tables()
ZR = 3.6541528853610087963519472518
ZINV_R = 0.27366123732975827203338247596

class PCG64:
    def __init__(self, state, inc):
        self.s, self.inc = state, inc
        self.bg = np.random.PCG64(); self.bg.state = {"bit_generator": "PCG64", "state": {"state": state, "inc": inc}, "has_uint32": 0, "uinteger": 0}
        self.buf = np.empty(0, np.uint64); self.i = 0
    def raw(self):
        if self.i == len(self.buf):
            self.buf = self.bg.random_raw(1 << 16); self.i = 0
        v = int(self.buf[self.i]); self.i += 1
        return v
    def double(self):
        return (self.raw() >> 11) * (1.0 / 9007199254740992.0)
    def raw_v(self, n):
        """The next n raw outputs at once (a fresh generator only)."""
        assert self.i == len(self.buf)
        return self.bg.random_raw(n)
    def normals(self, n):
        out = np.empty(n)
        for j in range(n):
            while True:
                r = self.raw(); idx = r & 0xff; r >>= 8; sign = r & 1
                rabs = (r >> 1) & 0x000fffffffffffff
                x = rabs * ZW[idx]
                if sign: x = -x
                if rabs < ZK[idx]: break
                if idx == 0:
                    while True:
                        xx = -ZINV_R * dmath.log1p(-self.double())
                        yy = -dmath.log1p(-self.double())
                        if yy + yy > xx * xx:
                            x = -(ZR + xx) if (rabs >> 8) & 1 else ZR + xx
                            break
                    break
                if (ZF[idx - 1] - ZF[idx]) * self.double() + ZF[idx] < dmath.exp(-.5 * x * x):
                    break
            out[j] = x
        return out

def sosfilt32(sos, x):
    """Biquads in series (transposed direct form II, a0 = 1) in float32, sample by sample."""
    f = np.float32; k = [[f(v) for v in row] for row in np.asarray(sos, np.float32)]
    z = [[f(0), f(0)] for _ in k]; out = np.empty(len(x), np.float32)
    for i, c in enumerate(np.asarray(x, np.float32)):
        for s, (b0, b1, b2, _, a1, a2) in enumerate(k):
            y = b0 * c + z[s][0]
            z[s][0] = b1 * c - a1 * y + z[s][1]
            z[s][1] = b2 * c - a2 * y
            c = y
        out[i] = c
    return out

def build(room, rate=48000):
    """room: dict from the stream (FORMAT.md). Returns int32 impulse response."""
    n = room["length"]
    g = PCG64(room["state"], room["inc"])
    t = np.arange(n) / float(rate) - room["predelay"]
    ramp = np.clip(t / room["fade"], 0, 1)
    imp = np.zeros(1024, np.float32); imp[0] = 1
    lp = sosfilt32(room["early_sos"], imp).astype(np.float64)
    h = np.zeros(n)
    for c in range(2):
        for (ms, gain, sign) in room["taps"]:
            off = int(rate * (ms + (-3.0 + 6.0 * g.double())) * 0.001)
            if not 0 <= off < n: raise ValueError("room tap outside")
            e = min(len(lp), n - off)
            h[off:off + e] += (0.5 * gain * sign) * lp[:e]
        ir = np.zeros(n, np.float32)
        for (lo, hi, rt, a, sos) in room["bands"]:
            noise = sosfilt32(sos, g.normals(n).astype(np.float32)).astype(np.float64)
            u = noise * dmath.exp_v(-6.91 * t / rt) * ramp
            dot = np.cumsum(u * u)[-1]
            if not (0 < dot <= 1.7976931348623157e308): raise ValueError("room band energy")
            ir = (ir.astype(np.float64) + u * a * dmath.sqrt((hi - lo) / (rate / 2) / dot)).astype(np.float32)
        h += 0.5 * ir.astype(np.float64)
    v = h * (room["gain"] * 2.0 ** 30) + 0.5
    v = np.where(v > -4.6e18, v, np.where(v != v, 0.0, -4.6e18)); v = np.where(v > 4.6e18, 4.6e18, v)
    q = np.floor(v)
    return q.astype(np.int64)

def parse(b):
    """The record's bytes back into the dict build() takes; ValueError if malformed."""
    import struct
    p = 0
    def take(fmt):
        nonlocal p
        n = struct.calcsize(fmt)
        if p + n > len(b): raise ValueError("room record truncated")
        v = struct.unpack_from(fmt, b, p); p += n
        return v
    (length,) = take("<I"); sh, sl, ih, il = take("<QQQQ"); predelay, fade, gain = take("<ddd")
    taps = [take("<ddb") for _ in range(take("<B")[0])]
    def sec():
        return [[s0, s1, s2, 1.0, a1, a2] for s0, s1, s2, a1, a2 in (take("<5f") for _ in range(take("<B")[0]))]
    early = sec(); bands = []
    for _ in range(take("<B")[0]):
        lo, hi, rt, a = take("<dddd"); bands.append((lo, hi, rt, a, sec()))
    if not (0 < length <= 48000 * 8): raise ValueError("room length")
    if not (0 <= predelay <= 1 and 0 < fade <= 1 and -1e6 <= gain <= 1e6): raise ValueError("room values")
    if not 1 <= len(early) <= 8: raise ValueError("room sections")
    for ms, tg, s in taps:
        if not (0 <= ms <= 10000 and -1e3 <= tg <= 1e3): raise ValueError("room tap")
    for lo, hi, rt, a, sos in bands:
        if not (0 <= lo < hi <= 24000 and 0 < rt <= 100 and -1e3 <= a <= 1e3 and 1 <= len(sos) <= 8): raise ValueError("room band")
    return dict(length=length, state=(sh << 64) | sl, inc=(ih << 64) | il, predelay=predelay, fade=fade,
                gain=gain, taps=taps, early_sos=early, bands=bands)

def record_bytes(room):
    import struct
    b = struct.pack("<I", room["length"])
    b += struct.pack("<QQQQ", room["state"] >> 64, room["state"] & (2**64 - 1), room["inc"] >> 64, room["inc"] & (2**64 - 1))
    b += struct.pack("<ddd", room["predelay"], room["fade"], room["gain"])
    b += struct.pack("<B", len(room["taps"])) + b"".join(struct.pack("<ddb", ms, g, s) for ms, g, s in room["taps"])
    sec = lambda sos: struct.pack("<B", len(sos)) + b"".join(struct.pack("<5f", s[0], s[1], s[2], s[4], s[5]) for s in sos)
    b += sec(room["early_sos"]) + struct.pack("<B", len(room["bands"]))
    b += b"".join(struct.pack("<dddd", lo, hi, rt, a) + sec(sos) for lo, hi, rt, a, sos in room["bands"])
    return b
