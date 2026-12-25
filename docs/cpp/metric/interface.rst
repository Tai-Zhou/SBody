Metric interface
================

Model selection
---------------

.. doxygenenum:: sbody::MetricType

.. doxygenstruct:: sbody::MetricParameters
   :members:
   :undoc-members:

.. doxygenfunction:: sbody::getMetricType

.. doxygenfunction:: sbody::createMetric

.. _dynamics:

Shared metric interface
-----------------------

The :cpp:class:`sbody::Metric` interface below documents the operations
shared by the models. The model pages list constructors and additional
methods. See :ref:`met-04` for the coordinate conventions.

.. doxygenenum:: sbody::TimeSystem

.. doxygenenum:: sbody::DynamicalSystem

.. doxygenenum:: sbody::MotionMode

.. doxygenclass:: sbody::Metric
   :members:
   :undoc-members:

Other declarations
------------------

The metric factory does not currently expose the Hayward model.

.. doxygenclass:: sbody::Hayward
   :members: Hayward
   :undoc-members:
