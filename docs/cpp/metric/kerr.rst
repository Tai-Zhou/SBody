Kerr and related metrics
========================

For Kerr, the :cpp:func:`innermost stable circular orbit radius <sbody::Metric::innermostStableCircularOrbitRadius>`
depends on spin and the direction of motion.
:cpp:func:`~sbody::Metric::fastShadow` returns ``StatusCode::NOT_IMPLEMENTED``.

.. doxygenclass:: sbody::Kerr
   :members: Kerr, getRho2, getDelta, fastTrace2D, energyAxialAngularMomentumToVelocity, photonPositionResidual
   :undoc-members:

The following three models return ``StatusCode::FAILURE`` from
:cpp:func:`sbody::Metric::fastTrace`.

.. doxygenclass:: sbody::KerrNewman
   :members: KerrNewman
   :undoc-members:

.. doxygenclass:: sbody::KerrTaubNUT
   :members: KerrTaubNUT
   :undoc-members:

.. doxygenclass:: sbody::KerrNewmanTaubNUT
   :members: KerrNewmanTaubNUT
   :undoc-members:

Kerr ray tracing
----------------

This structure holds the geometry and intermediate results of the Kerr
photon solver. For the observer-facing interface, see :cpp:func:`sbody::View::trace`.

.. doxygenstruct:: sbody::KerrFastTraceParameters
   :members:
   :undoc-members:
