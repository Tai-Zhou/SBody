Objects and orbits
==================

Particles
---------

.. doxygenclass:: sbody::Object
   :members:
   :undoc-members:

.. doxygenclass:: sbody::Particle
   :members:
   :undoc-members:

.. doxygenclass:: sbody::Star
   :members:
   :undoc-members:

See :ref:`obs-04` for the frequency shift applied by the hotspot model.

.. doxygenclass:: sbody::Hotspot
   :members:
   :undoc-members:

Accretion disks
---------------

.. doxygenclass:: sbody::Disk
   :members:
   :undoc-members:

.. doxygenclass:: sbody::NovikovThorneDisk
   :members:
   :undoc-members:

Vector and matrix aliases
-------------------------

The header ``object/object.hpp`` defines these fixed-size Boost.uBLAS
aliases in the global namespace.

.. doxygentypedef:: bounded_vector

.. doxygentypedef:: bounded_matrix
