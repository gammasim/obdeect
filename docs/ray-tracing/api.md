# Python API

The package exports the optical model and the helpers below; everything else is
internal. Units are metres, nanoseconds and nanometres. For frames, see
[Optical models](optical-models.md#frames-and-units).

## Optical models

Create an optical model with `optical_model_from_bundle` from a resolved telescope bundle. The
site bundle (`OBS-North` or `OBS-South`) gives the air group index; without a site bundle,
`propagation_group_index` is required. The C++ core validates the resulting structured Python object directly. `load` reads an
optical-model JSON file and checks its `sha256`; the native loader also accepts JSON text, which
it checks the same way.

```{eval-rst}
.. autoclass:: obdeect.ray_tracing.model.OpticalModel
   :members:

.. autofunction:: obdeect.ray_tracing.model.trace_many

.. autoexception:: obdeect.ray_tracing.errors.ModelError
```

## Photon streams

```{eval-rst}
.. autofunction:: obdeect.ray_tracing.stream.trace_stream

.. autofunction:: obdeect.ray_tracing.stream.ground_to_telescope_rotation

.. autofunction:: obdeect.ray_tracing.stream.minimum_input_plane_height_m
```

## Analysis

```{eval-rst}
.. autofunction:: obdeect.ray_tracing.psf.containment

.. autofunction:: obdeect.ray_tracing.psf.summary
```
