# Python API

Units are metres, nanoseconds and nanometres. For frames, see
[Optical models](optical-models.md#units-and-frames).

## Optical models

`optical_model_from_bundle` compiles an optical model from a resolved telescope bundle; its site
bundle gives the air group index (without a site bundle, `propagation_group_index` is required).
`OpticalModel.load` reads a compiled optical model.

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
