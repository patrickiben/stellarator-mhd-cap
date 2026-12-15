# Building the profile explorer

Open [the live page](https://patrickiben.github.io/stellarator-mhd-cap/) or open `START_HERE.html` in a local checkout. The plot, table, CSV exporter and integer check work without a network connection. For the paper and study links keep the repository together.

The [builder](build.py) verifies the SHA-256 digests of the three certified trial files and combines the markup, stylesheet, JavaScript and data in a single file. The output path must be new.

```sh
python3 -IBS site/build.py generated --video GJ5-mfIPD3U
cmp generated/profiles.json symmetry/profiles.json
cmp generated/index.html index.html
cmp generated/START_HERE.html START_HERE.html
```

The [profile table](../symmetry/profiles.json) uses one real cosine per frequency pair. Each triplet contains integer m, integer n and the full amplitude as a decimal string. Evaluate it as q cos(mθ + nφ), using radians. The 3D view exaggerates the variation and maps one toroidal field period to a full ring. The plot uses ordinary browser precision.

The integer check works on the embedded data. It assumes the bounds and mode conventions in [the paper](../paper/main.pdf). For the independent source checks use [the two scripts](../README.md#how-far-from-symmetry) and [the full replay](../REPRODUCE.md). The fourth trial file in the archived directory is experimental and excluded from the demo.
