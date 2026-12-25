.. _cpp-interpolation:

Interpolation
=============

See :doc:`/numerical_methods/interpolation` for the weights and equal-coordinate case.

.. doxygenfunction:: sbody::linearInterpolation(T, T, T, T, T)

.. doxygenfunction:: sbody::linearInterpolation(T, T, T, const boost::numeric::ublas::bounded_vector<T, N> &, const boost::numeric::ublas::bounded_vector<T, N> &, boost::numeric::ublas::bounded_vector<T, N> &)

.. doxygenfunction:: sbody::linearInterpolation(T, T, T, const boost::numeric::ublas::bounded_vector<T, N> &, const boost::numeric::ublas::bounded_vector<T, N> &, double[])

.. doxygenfunction:: sbody::interpolateSphericalPositionToCartesian

.. doxygenfunction:: sbody::smoothstep
