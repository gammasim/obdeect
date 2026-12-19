# obdeect-stream

obdeect-stream provides a versioned, columnar photon-stream format for imaging atmospheric
Cherenkov telescope simulations. It connects simulation stages through files or pipes,
preserving photon properties, coordinate frames and efficiency status.

Readers and writers are available in C++20, Python and C. Converters read CORSIKA 7 and
CORSIKA 8 output and generate input for sim_telarray, GrOptics and GrISUDet.

## Installation

Requires Python 3.14 or higher. Installation options include the stream package, CORSIKA 8 support and the full simulation chain.

```sh
pip install obdeect-stream              # Stream tools and APIs
pip install 'obdeect-stream[corsika8]'  # Stream tools and APIs with PyArrow for CORSIKA 8
pip install obdeect                     # All obdeect components
```

## Commands

Convert a CORSIKA 7 IACT EventIO file or a CORSIKA 8 Cherenkov output directory
to a photon stream. The CORSIKA 8 command requires the `corsika8` extra.

```sh
obdeect stream from-corsika run.iact > run.pst
obdeect stream from-corsika8 out/ > run8.pst
```

Inspect a stream, concatenate two streams, or save a copy while passing the stream
to another command.

```sh
obdeect stream cat --summary run.pst
obdeect stream cat run1.pst run2.pst > combined.pst
obdeect stream tee copy.pst < run.pst | obdeect stream cat --summary
```

For sim_telarray, omit `--bypass-optics` for ground-frame photons. Streams containing
camera-frame or telescope-frame photons require a bypass mode. The second example
uses mode 1 for a single-mirror telescope with photons at the camera entrance.

```sh
obdeect stream to-simtel run.pst > run.simtel
obdeect stream to-simtel --camera-map cam.txt --bypass-optics 1 camera.pst > camera.simtel
```

For GrOptics, start with a weighted ground-frame stream that includes CORSIKA shower
metadata and photon wavelengths after atmospheric propagation. Sample unit-weight
photons, then write GrISU photon text using the telescope positions in `TLLOC.dat`.

```sh
obdeect stream to-photons --seed 5 -o photons.pst weighted.pst
obdeect stream to-grisu --telescope-config TLLOC.dat photons.pst > run.grisu
```

[Stream documentation](https://gammasim.github.io/obdeect/stream/index.html) ·
[Command reference](https://gammasim.github.io/obdeect/stream/command-line.html) ·
[Repository](https://github.com/gammasim/obdeect)
