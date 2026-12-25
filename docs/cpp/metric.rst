Metrics
========

Model selection
---------------

.. doxygenenum:: sbody::MetricType

.. doxygenstruct:: sbody::MetricParameters
   :members:
   :undoc-members:

.. doxygenfunction:: sbody::getMetricType

.. doxygenfunction:: sbody::createMetric

Dynamics
--------

See :ref:`met-04` for the metric and angular conventions used in coordinate differences.

.. doxygenenum:: sbody::TimeSystem

.. doxygenenum:: sbody::DynamicalSystem

.. doxygenenum:: sbody::MotionMode

.. doxygenclass:: sbody::Metric
   :members:
   :undoc-members:

Post-Newtonian models
---------------------

.. doxygenclass:: sbody::PostNewtonian
   :members:
   :undoc-members:

.. doxygenclass:: sbody::PN1
   :members:
   :undoc-members:

Schwarzschild and Reissner–Nordström
------------------------------------

.. doxygenclass:: sbody::Schwarzschild
   :members:
   :undoc-members:

.. doxygenclass:: sbody::ReissnerNordstrom
   :members:
   :undoc-members:

Kerr and related metrics
------------------------

.. doxygenclass:: sbody::Kerr
   :members:
   :undoc-members:

.. doxygenclass:: sbody::KerrNewman
   :members:
   :undoc-members:

.. doxygenclass:: sbody::KerrTaubNUT
   :members:
   :undoc-members:

.. doxygenclass:: sbody::KerrNewmanTaubNUT
   :members:
   :undoc-members:

Other declarations
------------------

The metric factory does not currently expose the Hayward model.

.. doxygenclass:: sbody::Hayward
   :members:
   :undoc-members:
