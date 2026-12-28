# Incompatible layers in quaternary codes

**Vincent M. Stark** · [ORCID 0009-0007-8910-7064](https://orcid.org/0009-0007-8910-7064) · December 2026

[Read the preprint](layers.pdf) · [TeX source](layers.tex)

The proposed computer-assisted bounds are A₄(8,5) ≤ 96 and A₄(9,6) ≤ 82 for unrestricted codes. They give exact minimum lengths for 100 four-letter IDs. Nine positions suffice and are necessary for two substitutions. Allowing one known erasure as well raises that length to ten. The upper bounds on the required lengths use existing constructions in [Brouwer's table](https://aeb.win.tue.nl/codes/quaternary-1.html). Neither result claims the existence of a code attaining the proposed size ceiling.

## Reproduce the calculations

Use Linux, Python 3.10 or later and a C++20 compiler with unsigned 128-bit integers. Run in this directory. The drivers build in temporary directories with g++ by default. The two programs use no external data, optimization software or Python packages.

~~~sh
sha256sum -c SHA256SUMS
python3 -I -B bounds96/verify.py --jobs 4
python3 -I -B distance6/verify.py --bound 82 --jobs 6 --chunk 150
~~~

Each full run must finish with `FULL REGENERATION PASSED`. Keep `--bound 82` in the second command. Without it the driver tests only 84. Set `--jobs 1` for serial execution or add `--portable` to omit native machine optimizations. The original runs took approximately 105 and 86 minutes respectively. See the [distance-five run](bounds96/full.log) and [distance-six run](distance6/full82.log). Rebuild the manuscript separately with `tectonic layers.tex`.

## Check the proof

* Part I classifies six-position sections and grows them into layers. The [manifest](bounds96/cases/manifest.json) lists counts and digests. Each archived line gives a multiplicity followed by the words of a layer. Adding `--quick` skips regeneration of the size-25 lists and cannot establish completeness.
* Part II generates the layers from 45 starting classes. For a layer of 21 words the search excludes only companions with a necessary symbol count. The deduction on page 10 explains why this suffices. The [manifest](distance6/cases82.json) records counts, digests and search visits. The driver regenerates the lists before comparing them with these values.

These are internally tested proof candidates. Outside verification of coverage, symmetry reductions and pruning is welcome. The computational argument depends on those steps, beyond any agreement of file digests.

Vincent M. Stark directed the research and verification requirements. OpenAI Codex (GPT-6) developed the arguments, wrote and ran the programs and drafted the manuscript. An additional Codex agent reviewed the arguments and selected source routines, checked all 20,759 archived Part I lists and compared the Part II run summary with its manifest. This review did not repeat the multi-hour searches. No external peer review or table adoption is claimed.
