# Satellite laser pulses

Install the sources and propagation components to simulate satellite laser light.
A satellite pulse uses the point-source angular, spectral and temporal samplers.
Supply the satellite position and beam direction in WGS84 ECEF coordinates,
with positions in metres. For a geolocated beam sample at the same epoch, use
`SatelliteLaser.from_geolocated_sample` to derive the sensor-to-sample direction.
Use the laser's `footprint_ecef_m()` method to locate the reference footprint on
the WGS84 ellipsoid. For a monochromatic pulse, `photons_from_pulse_energy` converts the measured
energy in joules to photons. Use `bunch_size` to control the number of sampled
rays while keeping the expected emitted weight.

```python
from obdeect.propagation.scattering import ScatteringTable
from obdeect.sources.satellite import (
    SatelliteLaser,
    SatelliteReceiver,
    photons_from_pulse_energy,
    write_satellite_scatter,
)

# Synthetic equatorial example.
radius = 6_378_137.0
laser = SatelliteLaser(
    position_ecef_m=(radius + 400_000, 0, 0),
    direction_ecef=(-1, 0, 0),
    polarization_ecef=(0, 1, 0),
    emission={
        "photons": photons_from_pulse_energy(0.032, 355),
        "bunch_size": 1e12,
        "angular": {"kind": "cone", "angle_deg": 0.001},
        "spectrum": {"kind": "fixed", "wavelength_nm": 355},
    },
)
receivers = [SatelliteReceiver(1, 0.0, 0.05, 1_000.0, 2.0)]
write_satellite_scatter(
    "satellite.pst",
    laser,
    receivers,
    ScatteringTable("scattering.dat"),
    earth_radius_m=radius,
    seed=12,
    points_per_photon=32,
)
```

The telescope sphere centres use WGS84 geodetic latitude, longitude and ellipsoidal
height. The Earth ellipsoid blocks both legs of the path. Atmospheric altitude is
the geocentric radius minus `earth_radius_m`. Choose the reference radius for the
region being simulated and check the altitude mismatch along both legs for long
paths. The scattering table bounds the active atmosphere. Set the lowest node
below the region of interest and the highest node where remaining optical depth
is negligible. Terrain and refractive bending are outside this model.

Propagation samples points along the primary ray and aims scattered photons
uniformly in solid angle over each receiver sphere. The weight includes molecular
scattering, molecular plus aerosol extinction along both legs and the receiver
solid angle. Only molecular scattering generates secondary rays. A specified
linear polarization axis must be transverse to the beam axis. Its projection
into each primary ray's transverse plane is used to compute
$p = 3[1-(\hat e\cdot\hat q)^2]/(8\pi)$, where $\hat q$ is the outgoing direction.
Polarized runs require zero molecular depolarization. With no polarization axis
the molecular phase is azimuth averaged.

The output uses telescope-centred G sphere rows, with north, west and up axes.
`path` is the distance from scatter point to sphere entry and `zem` is the
atmospheric altitude at scattering. Arrival times include both legs and are
relative to the pulse epoch. An optional `AtmosphereProfile` adds straight-path
air delay. The writer marks atmosphere efficiency applied. Pass the stream
directly to a sphere-aware consumer such as ray tracing. Use
`iter_satellite_scatter` to inspect the weighted rows or to implement a custom
consumer.

For ATLID, extract the satellite position, geolocated sample, pulse energy and
epoch from a specific product record. Record the product version and profile and
whether the pulse energy refers to a single pulse or an average over several
shots. Use an Earth-fixed polarization axis derived from instrument orientation
for a measured comparison. An assumed axis can be used for a sensitivity study.
