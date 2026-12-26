# obdeect

<p align="center">
  <img src="docs/_static/images/obdeect_21ratio_small.jpg" alt="obdeect simulation chain for imaging atmospheric Cherenkov telescopes" width="800">
</p>

[![LICENSE](https://img.shields.io/badge/License-BSD_3--Clause-blue.svg)](https://github.com/gammasim/simtools/blob/main/LICENSE)
[![release](https://img.shields.io/github/v/release/gammasim/obdeect)](https://github.com/gammasim/obdeect/releases)
[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.23942573-blue)](https://doi.org/10.5281/zenodo.23942573)
[![pypyi](https://img.shields.io/pypi/v/obdeect)](https://pypi.org/project/obdeect/)

obdeect simulates the response of imaging atmospheric Cherenkov telescopes, from light emission through atmospheric propagation and telescope optics to camera readout.

obdeect builds heavily on the experience of detailed simulations in gamma-ray astronomy, including the excellent simulation codes sim_telarray (K. Bernlöhr; [arXiv:0808.2253](https://arxiv.org/abs/0808.2253)), GrISU (C. Duke, S. LeBohec), [GrOptics](https://github.com/groptics/GrOptics/tree/master) (C. Duke), [CARE](https://github.com/nepomukotte/CARE) (N. Otte), [ROBAST](https://github.com/ROBAST/ROBAST) (A. Okumura).

obdeect consists of C++20 components providing Python interfaces and command-line tools. They exchange photon streams and run independently or in pipelines. obdeect supports CORSIKA7, CORSIKA8, and sim_telarray. [simtools](https://github.com/gammasim/simtools) configures and runs the chain with CTAO [simulation models](https://gitlab.cta-observatory.org/cta-science/simulations/simulation-model/simulation-models).

[Documentation](https://gammasim.github.io/obdeect/) · [Quick start](docs/user-guide/quickstart.md) · [Installation](docs/user-guide/installation.md)

## Components

| Component | Command |
|---|---|
| Gamma-ray showers | `obdeect shower` |
| Artificial light sources | `obdeect sources` |
| Atmospheric propagation | `obdeect propagation` |
| Optical ray tracing | `obdeect ray-tracing` |
| Camera simulation | `obdeect camera` |
| Photon stream inspection and conversion | `obdeect stream` |

## Install

Requires Python 3.14 or later. To install all components and check their versions, run

```sh
python -m pip install obdeect
obdeect --version
```

For a single component, use its package name instead (e.g. `python -m pip install obdeect-sources`). See [Build from source](docs/user-guide/installation.md#from-source) for development instructions.

## Example

This pipeline simulates a point source 10 km above a telescope, from emission to camera readout.
Supply an [atmospheric transmission table](docs/propagation/extinction.md) for 2156 m (`atm.dat`) and use simtools to export the [optical model](docs/ray-tracing/optical-models.md) (`telescope.json`) and [camera model](docs/camera/model.md) (`camera.json`) for the same telescope.

```sh
obdeect sources run point-source --observation-level 2156 --spectrum fixed:wavelength_nm=400 \
    --position 0,0,10000 --photons 1e8 --events 5 --telescope-radius 12.5 \
  | obdeect propagation run --transmission atm.dat --site-altitude 2156 --seed 1 \
      --pathlen "$(obdeect propagation pathlen telescope.json)" -i - -o - \
  | obdeect ray-tracing trace-stream --model telescope.json --seed 7 \
      --pointing-zenith-deg 0 --pointing-azimuth-deg 0 \
  > light.pst
obdeect camera run camera.json light.pst --seed 3 --nsb --output events.npz \
    --pointing-zenith-deg 0 --pointing-azimuth-deg 0 --eventio events.simtel
```

## Software Quality

[![CI-docs](https://github.com/gammasim/obdeect/actions/workflows/docs.yml/badge.svg)](https://github.com/gammasim/obdeect/actions/workflows/docs.yml)
[![CI-linter](https://github.com/gammasim/obdeect/actions/workflows/ci.yml/badge.svg)](https://github.com/gammasim/obdeect/actions/workflows/ci.yml)
[![CI-tests](https://github.com/gammasim/obdeect/actions/workflows/tests.yml/badge.svg)](https://github.com/gammasim/obdeect/actions/workflows/tests.yml)
[![CI-mutation](https://github.com/gammasim/obdeect/actions/workflows/mutation.yml/badge.svg)](https://github.com/gammasim/obdeect/actions/workflows/mutation.yml)

## Generative AI disclosure

The authors used generative AI tools, primarily Codex and Claude Code, to write all project code. Authors handle scientific development, planning, testing and validation.

## License and citation

BSD-3-Clause. See [LICENSE](LICENSE) and [CITATION.cff](CITATION.cff).
