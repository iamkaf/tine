# Tine

<p>
  <a href="https://github.com/iamkaf/tine/actions/workflows/ci.yml"><picture><source media="(prefers-color-scheme: dark)" srcset="https://shieldcn.dev/github/ci/iamkaf/tine.svg?workflow=ci.yml&amp;branch=main&amp;variant=outline&amp;size=sm&amp;font=geist&amp;mode=dark"><img alt="CI status" src="https://shieldcn.dev/github/ci/iamkaf/tine.svg?workflow=ci.yml&amp;branch=main&amp;variant=outline&amp;size=sm&amp;font=geist&amp;mode=light"></picture></a>
  <a href="LICENSE"><picture><source media="(prefers-color-scheme: dark)" srcset="https://shieldcn.dev/badge/license-MIT.svg?variant=outline&amp;size=sm&amp;font=geist&amp;mode=dark"><img alt="MIT license" src="https://shieldcn.dev/badge/license-MIT.svg?variant=outline&amp;size=sm&amp;font=geist&amp;mode=light"></picture></a>
  <picture><source media="(prefers-color-scheme: dark)" srcset="https://shieldcn.dev/badge/Written_in-freestanding_C-a78bfa.svg?logo=lu:Code&amp;variant=secondary&amp;mode=dark" /><img alt="Written in freestanding C" src="https://shieldcn.dev/badge/Written_in-freestanding_C-a78bfa.svg?logo=lu:Code&amp;variant=secondary&amp;mode=light" /></picture>
  <picture><source media="(prefers-color-scheme: dark)" srcset="https://shieldcn.dev/badge/Music-7×_smaller_than_Opus-f59e0b.svg?logo=lu:Music&amp;variant=secondary&amp;mode=dark" /><img alt="Music seven times smaller than Opus" src="https://shieldcn.dev/badge/Music-7×_smaller_than_Opus-f59e0b.svg?logo=lu:Music&amp;variant=secondary&amp;mode=light" /></picture>
</p>

Tine is a music codec for games that ship on a floppy disk. It stores music as
what it is made of rather than as a waveform: the score, each instrument's
recorded notes as small models (decaying partials for struck and plucked notes,
spectral lines and shaped noise for bowed and blown ones), additive synth
voices, and a hall reverb rebuilt from its seed. A C decoder renders each piece
to 48 kHz mono PCM at load time. The format is in [FORMAT.md](FORMAT.md).

- **Small.** A game's three pieces, 111 seconds of music, in 40,952 bytes: a
  seventh of Opus at 20 kbps.
- **One file of C.** `tine.c` builds with one `cc` line, needs no C library but
  `memcpy`, `memmove`, `memset` and `memcmp`, and takes its memory from the caller.
- **The same bytes everywhere.** The decoder is held to IEEE double arithmetic
  in a fixed order with its own `exp`, `log`, `sqrt` and `sincos`, so every
  compiler and machine renders a piece to the same samples. A Python reference
  decoder (`src/tine.py`) is held to it byte for byte.

## Numbers

Sizes are the bank as LZMA packs it (raw LZMA1), the way a floppy built with
floplib stores every file. A bank of one piece holds only the instruments that
piece plays; the three pieces in one bank share theirs.

| Piece | Length | Opus 20 kbps | Tine, alone | Tine, one bank |
|---|---:|---:|---:|---:|
| In-game loop | 76.8 s | 196,891 | 26,707 | |
| Title loop | 28.8 s | 74,395 | 23,942 | |
| Game over | 5.6 s | 15,194 | 6,137 | |
| All three | 111.2 s | 286,480 | 56,786 | 40,952 |

In a listening test on the title, against Opus at about the same size (42 KB),
the listener preferred Tine.

Against the masters (loudness difference over 80 ERB bands, lower is closer):

| Piece | Loudness difference | SNR |
|---|---:|---:|
| In-game loop | 3.4% | 16.3 dB |
| Title loop | 4.9% | 14.5 dB |
| Game over | 2.0% | 19.7 dB |

The decoder, for x86-64, built with GCC 16.2 using `-Os -ffreestanding`:

| | Code + read-only data | LZMA |
|---|---:|---:|
| `tine.c` | 22,333 | 11,548 |

Decoding, single-threaded on a Ryzen 7 5700X, and the arena each piece needs:

| Piece | Time | Per second of music | Arena |
|---|---:|---:|---:|
| In-game loop | 2.43 s | 32 ms | 128 MB |
| Title loop | 1.89 s | 66 ms | 96 MB |
| Game over | 0.28 s | 50 ms | 32 MB |

## Decode

```sh
cc -std=c11 -O2 -ffp-contract=off -DTINE_MAIN -o tine src/tine.c
./tine bank.tine 0 piece0.raw      # 16-bit little-endian mono, 48 kHz
```

The command line takes its arena size in MB from `TINE_WORK_MB` (1024 if unset).

In a program: `#include "tine.h"`, compile `tine.c` (it includes `room.c` and
`conv.c` beside it) with `-ffp-contract=off`, and call `tine_decode` with the
bank, an output buffer and a work arena:

```c
int64_t n = tine_decode(bank, len, piece, out, cap, work, wsize);
/* n samples in out, or TINE_EBANK (a malformed bank) or TINE_EMEM (too little room) */
```

A program that must keep running meanwhile, such as a game rendering its
music over its ticks, renders the same samples a step at a time:

```c
int64_t n = tine_start(bank, len, piece, out, cap, work, wsize);   /* reads the bank */
while (n >= 0 && tine_step(work, 1000000) == 0) { /* a tick's other work */ }
```

Each step does work until its cost passes the budget given (1,000,000 is a
few milliseconds here). One item of work cannot be split: the longest, the
room and the longest instrument, take about 100 ms each here.

Any bytes at all are safe to give it: a malformed bank is refused, and nothing
is read or written outside the buffers given. It is not reentrant, as the room
and the convolution keep 15 MB of static buffers.

There is no general encoder yet: banks are made from a score by a converter
written for one music tool.

## Tests

```sh
python3 tests/test.py [mutants] [bank ...]
```

The C decoder must give the Python reference's bytes on a small bank that covers
the format and on any bank given. Then mutated banks: both decoders must reject
them alike or decode them alike, and the C decoder, built with address and
undefined-behaviour sanitizers (clang), must survive every one. The tests need
numpy; decoding needs no Python at all.

## License

MIT; see [LICENSE](LICENSE).
