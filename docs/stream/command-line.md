# Command line

`obdeect stream` inspects, copies and converts photon streams. The commands can
read from standard input and write to standard output. The CORSIKA 8 converter
takes a directory as input.

## Stream summary

```sh
obdeect stream cat --summary run.pst
```

For example, converting the CORSIKA 7 test file
`src/stream/cpp/tests/data/photons3d.iact` gives these final lines.

```text
photons per telescope:
  telescope 1: 6 photons, weight sum 21.5
  telescope 2: 3 photons, weight sum 7
total: 9 photons, weight sum 28.5
```

- **Records** at the top of the summary count runs, events, telescope blocks and
  photon chunks. A chunk can contain many rows.
- The **photons** field counts rows. Six rows at telescope 1 represent
  a weight of 21.5 because a row can hold a photon bunch.
- **Weight sum** adds the weights across events and array reuses for each telescope.
  For individual events, [read the stream in Python](python.md).
- To predict photoelectrons, simulate [camera detection](../camera/index.md).

## Stream concatenation and copying

```sh
obdeect stream cat run1.pst run2.pst > all.pst
obdeect stream tee copy.pst < run.pst | obdeect stream cat --summary
```

- `cat` keeps the runs separate and writes one final `stream_end` record.
  The camera accepts at most one run per input, so process separate runs individually.
- `tee` saves the same records to each named file and passes them to the next command.
- A failed write, including a full disk or closed pipe, returns exit status 1, also at the final
  flush or when a file is closed.
- `to-simtel`, `to-grisu` and `to-photons` refuse an output file that is the input file (also
  through links) and write to a new partial file `<name>.<random>.part`, renamed only when the
  conversion succeeded. A failed conversion leaves no output and keeps an earlier file of the same
  name. Input with a missing `stream_end` or with data after it is an error in all commands.

## Camera simulation

The camera simulation accepts a stream at the focal surface directly.

```sh
obdeect camera run camera.json -i camera.pst --seed 7 --output readout.npz
```

- `obdeect camera run --eventio` adds [camera readout in EventIO](../camera/output.md#eventio-output).
  The `to-simtel` converter instead exports photons for another simulator.
- See [Pipelines](../user-guide/pipelines.md) for the steps from emission to readout.
- Use `--help` with any command. `obdeect --version` reports the installed component
  versions and the photon-stream format version.

## Photon import and export

| Task | Command |
|---|---|
| Import [CORSIKA 7 IACT EventIO](corsika7.md) | `obdeect stream from-corsika run.iact > run.pst` |
| Import [CORSIKA 8 Parquet](corsika8.md) | `obdeect stream from-corsika8 out/ -o run.pst` |
| Sample [unit-weight photons](grisu.md#unit-weight-photons-in-the-field-of-view) | `obdeect stream to-photons --seed 5 -o photons.pst weighted.pst` |
| Export [sim_telarray input](../simtools/sim-telarray.md) from the ground frame | `obdeect stream to-simtel ground.pst > input.iact` |
| Export [GrISU photon text](grisu.md) | `obdeect stream to-grisu --telescope-config TLLOC.dat photons.pst > run.grisu` |
