Schwarzschild and Reissner–Nordström
====================================

Schwarzschild implements :cpp:func:`sbody::Metric::fastShadow`.
For Reissner–Nordström, :cpp:func:`sbody::Metric::fastTrace` returns
``StatusCode::FAILURE``.

.. doxygenclass:: sbody::Schwarzschild
   :members: Schwarzschild
   :undoc-members:

.. doxygenclass:: sbody::ReissnerNordstrom
   :members: ReissnerNordstrom
   :undoc-members:
