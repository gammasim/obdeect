# obdeect-camera

Camera response of Cherenkov telescopes: photons at the focal surface to photoelectrons,
electronics signals, local triggers, array trigger decisions and readout. The camera
configuration is a versioned native camera model that simtools writes from the resolved
simulation-model parameters. The C++20 core uses only the standard library.

```sh
pip install obdeect-camera      # this component only (also installs obdeect-stream)
pip install obdeect             # all obdeect components
```

Requires Python 3.14 or higher.

## Commands

```sh
obdeect camera check model.json      # validate a native camera model and print a summary
```

Status: development. Scientific parity with the reference simulation is not yet established; see
`docs/camera/`.
