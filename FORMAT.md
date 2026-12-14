# The bank

A bank holds a game's music: a few **templates** (recorded notes, stored as
models), two kinds of **patches** (additive synth voices), one **room** (a hall
reverb, built from a seed), and **pieces**, each a list of events that play
templates and patches. The decoder renders a piece to 48 kHz mono 16-bit PCM.

The reference decoder is `src/tine.py`; the C decoder `src/tine.c` gives the same
bytes. Everything below is in the order the decoder reads it.

## Arithmetic

Every value is an IEEE 754 double, computed with `+ - * /`, comparisons,
`floor`, and these functions of our own, so both decoders round alike:

| Name | Definition |
|---|---|
| `exp(x)` | Cody–Waite reduction by ln 2, Taylor series to r¹³, scale by 2ᵏ. 0 when `x < -708` (or NaN), `exp(709)` when `x > 709`. |
| `log(x)` | `x = m·2ᵉ` with `m` in [√½, √2), series in `s = (m-1)/(m+1)` to s²⁷. 0 unless `x` is a normal positive number. |
| `sqrt(x)` | 8 Newton steps from `0.75·2^⌊(e+1)/2⌋`. 0 unless `x` is normal and positive. |
| `sincos(θ)` | `k = floor(θ·2/π + ½)`, `r = (θ - k·PIO2_HI) - k·PIO2_LO`, Taylor sin to r¹⁵ and cos to r¹⁶, then by `k mod 4`. θ outside ±10¹⁵ (or NaN) counts as 0. |
| `pow(a, b)` | `exp(b·log(a))` |

`PIO2_HI = 1.5707963267341256`, `PIO2_LO = 6.077100506506192e-11`. Expressions
are evaluated left to right as written; no fused multiply-add (`-ffp-contract=off`).

**Phasors.** `z_i = A·pⁱ` for `i < n` is computed in blocks of 64:
`R_0 = 1`, `R_j = R_{j-1}·p`; `P = R_63·p`; `B_0 = A`, `B_b = B_{b-1}·P`;
`z_{64b+j} = B_b·R_j`. A complex product `(a+bi)(c+di)` is `(ac - bd) + (ad + bc)i`;
a real phasor (`A`, `p` real) uses real products alone.

**Curves.** A gain or a pitch given by points `(x_k, v_k)` (integer `x`,
ascending) and a scale `s` is `exp(s·v_0)` before `x_0`, `exp(s·v_last)` from the
last point on, and between `x_k` and `x_{k+1}` the real phasor with
`p = exp(s·slope)`, `slope = (v_{k+1} - v_k)/(x_{k+1} - x_k)`, starting at
`A = exp(s·(v_k + (t_0 - x_k)·slope))`, `t_0` its first sample (`max(x_k, 0)`).

**FFT.** Radix-2 decimation in time, twiddles `cos, sin(2πk/M)` by octant from
the Taylor series. An inverse DFT of any length `N`,
`out_t = Σ_k z_k e^{+2πikt/N}`, is Bluestein's: chirp `w_m = e^{iπ(m² mod 2N)/N}`,
convolution by FFTs of size `M`, the least power of two ≥ `2N-1`; the result is
`(w_t^r·c_t^r - w_t^i·c_t^i) + (w_t^r·c_t^i + w_t^i·c_t^r)i`, `c` the convolution's
first `N` values over `M`.

## Container

```
"TINE"  u8 planes (26)  then per plane: u8 width (1, 2, 4 or 8), u32 count, count values
```

All little-endian, signed. A plane is a stream of integers; the decoder reads
each plane in order with its own cursor. The `f64` plane holds doubles by their
bits and has width 8; every other plane has width 1, 2 or 4. Splitting the values
into planes keeps like with like, so a general compressor (LZMA) packs the bank
well; the format itself has no entropy coder.

The planes: `hdr f64 room att k J decay dfreq mdb mph bin ldb lph nb ne ev key rate pos0 pc.dt pc.c tone g.n g.dt g.db syn`.

Below, `hdr: a, b` means read `a` then `b` from `hdr`; *Δ* means the plane holds
differences and the value is the running sum.

## Header

```
hdr: version (1), templates, pieces, patches, edges
hdr: frames × pieces          each piece's length, as its own header gives it
hdr: edge Hz × edges          noise bands, ascending, shared by all templates
```

The lengths let a player size its buffers, or a tool list the pieces, without
reading further.

## Templates

```
hdr: kind, rate, n            kind 0 modal, 1 looped; n samples at rate
```

### Modal (kind 0): decaying partials and an exact attack

```
f64: f0, B, q, dbstep
hdr: phbits, s, c, partials
att: s + c values Δ           the attack, times q
then per partial:
  k: k Δ      J: J            harmonic number, components
  per component: decay, dfreq, mdb, mph
```

Partial `k` sits at `f_k = k·f0·sqrt(1 + B·k·k)`. A component has decay
`d = exp(decay·0.01)/rate` and angle `w = 2π·(f_k + dfreq·0.01)/rate` per sample,
amplitude `A = exp(mdb·dbstep·ln10/20)·e^{i·2π·mph/2^phbits}·e^{i·(w·s mod 2π)}`,
and adds `Re(A·pⁱ)`, `p = exp(-d)·e^{iw}`, to sample `s + i`, components in
order. Then `x_t = a_t·(1 - u_t) + y_t·u_t` with `u_t = clamp((t - s)/c, 0, 1)`,
`a` the attack (0 past `s + c`). A template's samples are kept as float32.

### Looped (kind 1): lines and noise, a head and a loop

```
hdr: a, b, c                  loop [a, b), head crossfade c
f64: dbstep    hdr: phbits
segment(head, length a + c, envelope)
segment(loop, length b - a)
```

A **segment** of length `N`:

```
hdr: lines
bin: bin Δ × lines            strictly ascending, ≤ N/2
ldb: level × lines  lph: phase × lines
nb: band level Δ × (edges - 1)
head only:  hdr: hop, frames   ne: envelope dB Δ × frames
```

Its spectrum `Z_k` (k ≤ N/2) holds each line,
`exp(level·dbstep·ln10/20)·e^{i·2π·phase/2^phbits}`, and in every other bin but 0
noise: band `j` covers bins `⌈edge_j·N/rate⌉` up to `⌈edge_{j+1}·N/rate⌉`, at
amplitude `exp(level_j·ln10/20)`, phase `2π·u_k`, `u_k` the k-th draw of PCG64
(state = seed, increment `0xda3e39cb94b95bdb`, `(next >> 11)·2⁻⁵³`) with seed
`2·template + 1` for the head and one more for the loop. Both spectra are made
Hermitian (`Z_{N-k} = conj Z_k`, imaginary parts of bin 0 and N/2 dropped), and
one inverse DFT of `lines + i·noise` (`(L^r - N^i) + (L^i + N^r)i`) gives the
lines as its real part and the noise as its imaginary part. They are added; the
head's noise is first scaled by
`exp(dB·ln10/20)` interpolated between frame centres `j·hop + hop/2`.

The template is the loop repeated (`loop[(t - a) mod (b - a)]`) under the head:
`x_t = head_t + loop_t·(1 - w_t)` for `t < a + c`, `w = 1` before `a` and
`½ + ½cos(π(t - a)/c)` after, and kept as float32.

## Patches

```
f64: gain, tilt, extra, tau, decay, release, pm_depth, pm_rate, vref, vexp, part
hdr: apow, fade, taps   f64: tap gain × taps
hdr: partials           per partial: f64: ratio, amp, phase, decay   hdr: pm (-1, 0, 1)
```

A note of pitch `n` (MIDI), velocity `v`, held `dur` seconds, `length` samples:
`f = 440·exp((n - 69)·ln2/12)`. Each partial is the imaginary part of a phasor
with `A = amp·e^{i·phase}` and `p = exp(-decay/48000)·e^{i·2π·ratio·f/48000}`; with
`pm_depth ≠ 0`, `air_t = pm_depth·Im(phasor(e^{i(f mod 2π)}, e^{i2π·pm_rate/48000}))`
and a partial with `pm = ±1` is `Im z·cos air + pm·Re z·sin air`. The sum is
shaped by `(1 - qᵗ)^apow · rᵗ` (`q = exp(-1/(tau·48000))`, `r = exp(-decay/48000)`,
both phasors), times `exp(-release·(t/48000 - dur))` (a phasor) once
`t/48000 - dur > 0`, times `gain·pow(440/f, tilt)`, faded linearly to 0 over the
last `fade` samples, times `tap gain·pow(v/vref, vexp)·part`.

## Room

```
hdr: bytes   room: the record's bytes (each & 255)
```

The record (little-endian): u32 length; u64 PCG64 state high, low, increment
high, low; f64 predelay, fade, gain; u8 taps, each f64 ms, f64 gain, i8 sign;
early filter: u8 sections, each f32 b0, b1, b2, a1, a2; u8 bands, each f64 lo,
hi, rt, a and its filter. The impulse response: for each of two channels, early
taps of a low-passed impulse at jittered delays, then per band Gaussian noise
(ziggurat, numpy's method) through the band's filter (float32, section by
section), shaped by `exp(-6.91·t/rt)` and a fade-in ramp, scaled to the band's
share; the two channels averaged, times `gain·2³⁰`, floored (clamped to ±4.6·10¹⁸)
and read back times `2⁻³⁰`. `src/room.py` is the reference.

## Pieces

```
hdr: frames, length, loop, roll, fade in, fade out, events
f64: room gain, gain, highpass Hz
then per event:  ev: frame Δ, kind
```

Events come in frame order: every frame Δ but the first is at least 0, so a
decoder can stream the piece, rendering each event just before the block it
starts in.

**kind 0, a template:**

```
key: template   hdr: length, points   rate: f32 bits   pos0: position·256
points ≥ 2:  pc.dt: time/96 Δ × points   pc.c: cents·4 Δ × points
tone: 0, or 1, cutoff/8, mix·100
g.n: points   g.dt: time/240 Δ × points   g.db: dB·10 Δ × points
```

Position `p_t = pos0 + t·rate`, or with points `p_0 = pos0`,
`p_t = pos0 + Σ_{i<t} rate·c_i`, `c` the curve of the cents points with scale
`ln2/1200`, summed in order. A looped template wraps
`p ≥ b` to `a + ((p - b) mod (b - a))`. The sample is a Catmull–Rom cubic through
the four nearest template samples (0 outside the template; positions clamped to
[-8, n + 8]). A tone filter mixes `lo + (x - lo)·mix`, `lo` a 2-pole Butterworth
low pass at the cutoff, run forwards then backwards. The gain is the curve of
the dB points with scale `ln10/20`.

**kind 1, a patch's note:**

```
syn: patch, n, v, tap, dur·768000, length
```

Template events add into one buffer, notes into another. The first goes through
a 2-pole Butterworth high pass; the two are summed (`dry`). The room adds
`conv(dry, room)·room gain` (partitioned convolution, blocks of 4096, spectra
stored as float32). A looping piece folds everything past `frames` back onto
the start. Then `·gain`, rotated right by `roll`, faded in linearly over `fade in`
samples and out over `fade out`, `·32768`, rounded half to even and clamped to
±32767.

## Rejected banks

A decoder rejects a bank, and both decoders reject the same banks, when:
a plane is short, too wide or past the end; a count, index, rate or length
falls outside the bounds in `src/tine.py`; positions in a list do not strictly
ascend; events are out of frame order; a double that must be finite is not; or the room record is truncated
or out of range. Nothing is read outside the bank and nothing is written outside
the caller's buffers.

## Memory

The C decoder takes all its memory from the caller: an arena (`work`) and the
output. It streams a piece in blocks of 4096 samples, so the arena holds two
rings as long as a block and the longest event, the start of a looping piece
until its tail has folded on, the templates the piece plays (as float), the
longest note, the FFTs' twiddles for the longest transform, Bluestein's tables
for the segment lengths templates share (up to 12 MB), and scratch for one
template or event at a time: about 48 MB for a 77-second piece, 36 MB with its
templates kept. The room and the convolution also use 16 MB of static buffers,
and keep the room's response for the next piece with the same room.
Given memory for them (`tine_keep`), the templates live there instead of in
the arena, all of the bank's as float, each made once for every piece after.
