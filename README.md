# Windows from water: the code

The simulation and scripts behind [Windows from water](https://kransbessie.github.io), an essay on the patterns that softly shaken water should draw in cups with straight walls. Everything here is simulated. None of it has been checked against real water yet.

By kransbessie.

## What is here

- `cup/*.jai`: the simulation, in [Jai](https://en.wikipedia.org/wiki/Jai_(programming_language)). It follows [Zhang and Viñals' equations](https://arxiv.org/abs/patt-sol/9701009) for gentle ripples on a shaken liquid.
- `cup/*.py`: the formula from part 3, the search from part 4, and the scripts that count rays and paint pictures.
- `cup/out/*/jobs`: the settings of the runs behind the essay, one run per line.
- `table/tones.py`: writes tone files for trying the 7 cm round cup on a loudspeaker.

The web pages, with the JavaScript version of the formula, are in [kransbessie.github.io](https://github.com/kransbessie/kransbessie.github.io).

## The formula, without the simulation

You need Python with the packages in `requirements.txt`. Run the scripts from the `cup` folder.

    pip install -r requirements.txt
    cd cup
    python -c "from side import formula; from walls import cup; r, box = cup(7); formula(7, [(30, 1)], r, box).save('seven.png')"

`draw.py` is the formula itself, in about 30 lines. `python check_js.py path/to/cup.js` compares it with the version in the browser and needs Node.

## The simulation

`cup/cup.exe` is ready to run on 64-bit Windows. It needs a processor with AVX2, which most made since about 2015 have. It is not signed, so Windows may warn you the first time. If it says that `VCRUNTIME140.dll` is missing, install Microsoft's [Visual C++ Redistributable](https://learn.microsoft.com/en-us/cpp/windows/latest-supported-vc-redist). There is no ready-made program for Mac or Linux. `cup test` checks the program against textbook values and takes about a quarter of an hour; `cup test ripple` runs only the first check.

    cd cup
    cup test
    cup run tones=30:0.8 sides=7 cup=0.03633 box=0.09 meniscus=0.0004 n=128 dt=0.000595 noise=1e-6 seconds=3 shots=28 stop=9 png=seven

`cup` without arguments opens a window: keys 1 to 4 choose the sound, up and down change the loudness, F slows it down. The settings are listed at the top of `main.jai` and in `run`.

To build it yourself you need the Jai compiler, which is in a closed beta: `jai build.jai`, with beta 0.3.003.

`bash batch.sh nf2 4` runs every line of `out/nf2/jobs`, four at a time.

## Where each part of the essay comes from

| In the essay | Job lists in `out/` | Scripts |
|---|---|---|
| Notre-Dame, 28.25 and 35 Hz | `p`, `x` | `glass.py`, `lights.py` |
| Amiens, five walls | `v`, `w` | `pairs.py`, `lights.py` |
| Cups with 3 to 13 walls | `n` (308 runs), `nf` and `nf2` (fine grid) | `walls.py`, `count_walls.py`, `pics.py` |
| How well the formula matches | the same, and `n7` | `compare.py`, `strength.py`, `predict.py`, `dials.py` |
| Two notes in a seven-walled cup | `n7`, `pair7b`, `pair7c` | `pairs7.py`, `predict.py`, `robust.py`, `mk.py`, `pair_counts.py` |
| Long ripples lost at the rim | | `rimloss.py` |
| Drawn windows, straight walls | | `windows.py`, `back.py`, `findwin.py`, `chord.py`, `chance.py` |
| Drawn windows, cut rim | `rim`, `rimwin` | `rimtest.py`, `rimfind.py`, `rimchord.py`, `rimjobs.py`, `rimshow.py`, `which.py` |

The scripts are the ones I used, in the order I needed them. They are short and dense, and some expect the output of an earlier one. The 308 runs on the coarse grid write about 570 MB.

## Licence

MIT, see `LICENSE`. `cup.exe` also contains FreeType and stb_image_write. Portions of this software are copyright © The FreeType Project ([freetype.org](https://freetype.org)). All rights reserved.
