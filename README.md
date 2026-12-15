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
| In-game loop | 76.8 s | 196,891 | 27,164 | |
| Title loop | 28.8 s | 74,395 | 24,228 | |
| Game over | 5.6 s | 15,194 | 6,146 | |
| All three | 111.2 s | 286,480 | 57,538 | 41,676 |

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
| `tine.c` | 32,485 | 16,557 |

Decoding, single-threaded on a Ryzen 7 5700X, and the arena each piece needs:

| Piece | Time | Per second of music | Arena | First half second ready |
|---|---:|---:|---:|---:|
| In-game loop | 1.31 s | 17 ms | 48 MB | after 106 ms of work |
| Title loop | 0.80 s | 28 ms | 47 MB | after 165 ms |
| Game over | 0.17 s | 30 ms | 14 MB | after 89 ms |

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

A game renders the same samples a step at a time, a step a frame, and can
start playing long before the piece is done: the render streams, block by
block, and `tine_ready` says how much of `out` may be played.

```c
int64_t n = tine_start(bank, len, piece, out, cap, work, wsize);   /* reads the bank */
/* each frame: */
int r = tine_step(work, 2000000);          /* 0: more to do; 1: done */
int64_t ready = tine_ready(work);          /* samples of out that may be played */
```

A step stops once its work passes the budget. A unit is about half a nanosecond
of a desktop's work, natively or in a browser's WebAssembly, so 2,000,000 is
about a millisecond; the longest single item of work, which a step cannot
split, about 0.1 ms. A looping piece's start takes the tail of its end only
when the render is done; until then `out` holds the start as it sounds on a
first play.

A game that plays several pieces of a bank can keep the templates between
them: with `tine_keep(mem, size)`, memory that holds every template of the
bank (19 MB for the three pieces above), each template is made once, by the
first piece that plays it, and the room's response is kept whenever the next
piece has the same room. The samples are the same; on the bank above, the
in-game loop after the title renders in 1.15 s, its first half second ready
after 18 ms of work, and each piece's arena is 36 MB at most.

```c
tine_keep(keep, keep_size);                /* once; keep it while you render */
```

A program that renders ahead, on a thread of its own, can take steps back:
`tine_kept` notes what a job has kept so far, and `tine_keep_first` goes back
to such a note when the job is dropped, so the next piece takes the same steps
as if the job had stopped there.

Any bytes at all are safe to give it: a malformed bank is refused, and nothing
is read or written outside the buffers given. It is not reentrant, as the room
and the convolution keep 16 MB of static buffers.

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
