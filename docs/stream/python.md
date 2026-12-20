# Analysing photons with Python

`obdeect.stream.Reader` reads one chunk at a time. This example estimates the
wavelength distribution for telescope 1 across all events and array reuses in a file.

- Each row contributes its weight `w` to the wavelength bin.
- Missing wavelengths and the value zero mean the wavelength has yet to be assigned.
- The example reports the weight outside the chosen interval separately.

```python
import numpy as np
from obdeect.stream import Reader

edges = np.arange(250, 751, 10)  # 10 nm bins from 250 to 750 nm
spectrum = np.zeros(len(edges) - 1)
unassigned = 0.0
outside = 0.0

with Reader("run.pst") as reader:
    for record in reader:
        if record["type"] != "photons" or record["telescope_id"] != 1:
            continue
        columns = record["columns"]
        if not columns:
            continue
        weight = columns["w"].astype(np.float64)
        if "wavelength" not in columns:
            unassigned += weight.sum()
            continue
        wavelength = columns["wavelength"]
        unassigned += weight[wavelength == 0].sum()
        outside += weight[
            (wavelength != 0) & ((wavelength < edges[0]) | (wavelength > edges[-1]))
        ].sum()
        spectrum += np.histogram(wavelength, bins=edges, weights=weight)[0]

print("Bin centres [nm]", (edges[:-1] + edges[1:]) / 2)
print("Photon weight per bin", spectrum)
print("Unassigned", unassigned, "Outside range", outside)
```

## Interpreting the spectrum

- A consistent spectrum requires the same frame throughout the sample.
- The sum of the bins and both excluded weights should match the telescope's weight
  sum in [the command-line summary](command-line.md#stream-summary), up to rounding.
- Ground and focal-surface spectra should cover the same events, reuses and
  telescope. The [efficiency status](efficiency-status.md) identifies applied factors.
  An efficiency bound can change the stored spectrum before the camera runs.
- The histogram gives weighted counts for this sample. Deriving an astrophysical flux
  also requires the exposure, simulated area and event weights.
