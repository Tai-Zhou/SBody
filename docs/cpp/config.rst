Configuration and execution
===========================

Runtime options
---------------

Call ``RuntimeConfig::validate()`` to resolve the metric name before passing
the configuration to :cpp:func:`sbody::particleMotion`. See :doc:`metric`
for the available models and :doc:`math/constants` for scalar precision.

.. doxygenstruct:: sbody::RuntimeConfig
   :members:
   :undoc-members:

Orbit calculation
-----------------

The command-line program calls this routine to integrate an orbit and
write samples. See :doc:`file` for output formats and :doc:`infra` for
status codes.

.. doxygenfunction:: sbody::particleMotion

Benchmarks
----------

.. doxygenfunction:: sbody::serialBenchmark

.. doxygenfunction:: sbody::parallelBenchmark
