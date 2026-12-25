C++ API reference
=================

Browse by topic below, or look up a symbol in the :ref:`alphabetical index <genindex>`.
Most declarations are in the ``sbody`` namespace.

Foundations
-----------

- :doc:`infra` — inspect status codes, configure logging, and report progress.
- :doc:`math` — select scalar precision, transform coordinates,
  :ref:`interpolate states <cpp-interpolation>`, and solve equations.
- :doc:`unit` — convert between physical and geometrized units for a given central mass.

Model an observation
--------------------

- :doc:`metric` — choose a spacetime model and look up the shared
  :cpp:class:`sbody::Metric` interface.
- :doc:`object` — work with particles, stars, hotspots, and disks.
- :doc:`view` — trace photon paths, find screen coordinates, and compute flux.

Run a calculation
-----------------

- :doc:`file` — write samples in CSV or NumPy format.
- :doc:`config` — configure an orbit or run a benchmark.

.. toctree::
   :hidden:
   :maxdepth: 2

   infra
   math
   unit
   metric
   object
   view
   file
   config
