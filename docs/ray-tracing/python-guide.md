# Python usage

```python
from obdeect.ray_tracing import DETECTED, OpticalModel

model = OpticalModel.load("lst.json")
photons = model.star_photons(100_000, seed=2, towards_source=(0.0087, 0.0, 0.99996))
arrivals = model.trace(photons, seed=2)
image = arrivals["position_m"][arrivals["status"] == DETECTED]
```

Use `optical_model_from_records` to compile structured simulation-model records (with the air
group index, `propagation_group_index`), or `optical_model_from_simulation_models` to read them
from a checkout. `save` and `load`
store the compiled optical model as JSON.

`trace` takes photons as arrays: `position_m` (n, 3), `direction` (n, 3, unit
vectors), `wavelength_nm`, `time_ns`, `weight` and `photon_id` (uint64; a photon's
random numbers depend only on the seed and its id). It returns, per photon:

| Array | Meaning |
| --- | --- |
| `status` | index into `STATUS_NAMES`: detected, missed_primary, missed_secondary, missed_focal_surface, blocked, invalid_input, numerical_failure, non_sequential (not produced; reserved), direct_focal (a plane focal surface from its receiving side before the last mirror), bounce_limit (16 reflections), blocked_camera_window (lost at the camera window rim), camera_window_total_reflection (total internal reflection at the camera window); see [Optical models](optical-models.md#reflecting-sides-and-photons-from-below) |
| `terminal_surface` | id of the surface the photon ended on (focal surface, obscurer, mirror) |
| `position_m`, `direction` | at the focal surface, or where the photon was lost |
| `path_length_m`, `time_ns` | geometric path; time with the model's group index |
| `weight` | input weight times the applied responses; zero when lost |
| `primary_point_m`, `primary_surface`, `primary_incidence_deg` | reflection on the primary |
| `secondary_point_m`, `secondary_surface`, `secondary_incidence_deg` | reflection on the secondary (NaN for single-mirror telescopes) |
| `focal_incidence_deg` | angle to the focal-surface normal |
| `reflections` | number of reflections of the photon (on either mirror) |
| `window_incident_weight` (optional) | photon weight immediately before the window's outer interface, including upstream responses when `apply_responses=True`; NaN if the window was not reached |
| `window_transmission` (optional) | window-only throughput, excluding the incident weight and all other surfaces; zero for window-caused losses, NaN if the window was not reached or traversal was interrupted, otherwise the product of both Fresnel transmissions and material transmission |

`trace` returns the standard arrays by default. Request the optional window diagnostics explicitly when needed:

```python
detected = model.trace(
    photons,
    seed=2,
    outputs=(
        "position_m",
        "direction",
        "time_ns",
        "weight",
        "index",
        "window_incident_weight",
        "window_transmission",
    ),
    detected_only=True,
)
```

`outputs` lists the arrays to return; an unknown name raises `ValueError`. With
`detected_only=True`, only detected photons are returned, in input order, and `index`
gives each one's row in the input. Values match the full trace for any `threads`.

`classify_losses=False` (default `True`) reports a photon missing the primary as
`missed_primary`, even if an incoming obscurer would have blocked it first. This skips
the obscurer search; detected photons are the same either way.
