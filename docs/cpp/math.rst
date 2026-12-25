Mathematics
===========

Constants
---------

.. doxygenvariable:: sbody::M_SQRT27

.. doxygenvariable:: sbody::EPSILON

.. doxygenvariable:: sbody::SIN_EPSILON

.. doxygenvariable:: sbody::COS_EPSILON

.. doxygenvariable:: sbody::EPSILON_CIRCLE_AREA

.. doxygenvariable:: sbody::SAMPLE_NUMBER

.. doxygenvariable:: sbody::ANGLE_INTERVAL

.. doxygenvariable:: sbody::EPSILON_POLYGON_AREA

Scalar operations
-----------------

.. doxygenfunction:: sbody::sign

.. doxygenfunction:: sbody::power2

.. doxygenfunction:: sbody::power3

.. doxygenfunction:: sbody::power4

.. doxygenfunction:: sbody::squareRoot

.. doxygenfunction:: sbody::hypotSquare(T, T)

.. doxygenfunction:: sbody::hypotSquare(T, T, T)

.. doxygenfunction:: sbody::oppositeSign

.. doxygenfunction:: sbody::aMinusPlusB

Geometry and coordinate transformations
---------------------------------------

See :ref:`met-12` for the azimuth convention.

.. doxygenfile:: geometry.hpp
   :sections: innernamespace enum func

.. _cpp-interpolation:

Interpolation
-------------

See :doc:`/numerical_methods/interpolation` for the weights and equal-coordinate case.

.. doxygenfunction:: sbody::linearInterpolation(T, T, T, T, T)

.. doxygenfunction:: sbody::linearInterpolation(T, T, T, const boost::numeric::ublas::bounded_vector<T, N> &, const boost::numeric::ublas::bounded_vector<T, N> &, boost::numeric::ublas::bounded_vector<T, N> &)

.. doxygenfunction:: sbody::linearInterpolation(T, T, T, const boost::numeric::ublas::bounded_vector<T, N> &, const boost::numeric::ublas::bounded_vector<T, N> &, double[])

.. doxygenfunction:: sbody::interpolateSphericalPositionToCartesian

.. doxygenfunction:: sbody::smoothstep

Elliptic integrals
------------------

For background on the integral forms and reductions, see `GSL Manual <https://www.gnu.org/software/gsl/doc/html/specfunc.html#elliptic-integrals>`_, `Carlson (1988) <https://www.ams.org/mcom/1988-51-183/S0025-5718-1988-0942154-7/>`_, `Carlson (1989) <https://www.ams.org/mcom/1989-53-187/S0025-5718-1989-0969482-4/>`_, `Carlson (1991) <https://www.ams.org/mcom/1991-56-193/S0025-5718-1991-1052087-6/>`_, and `Carlson (1992) <https://www.ams.org/mcom/1992-59-199/S0025-5718-1992-1134720-4/>`_.

.. doxygenfunction:: sbody::carlsonRC

.. doxygenfunction:: sbody::carlsonRJ

.. doxygenfunction:: sbody::ellipticIntegral

.. doxygenfunction:: sbody::ellipticIntegral2Complex

.. doxygenfunction:: sbody::ellipticIntegral4Complex

Polynomial roots
----------------

.. doxygenfunction:: sbody::polySolveQuadratic

.. doxygenfunction:: sbody::polySolveCubic

.. doxygenfunction:: sbody::polySolveQuarticWithZero

.. doxygenfunction:: sbody::polySolveQuartic

Nonlinear systems
-----------------

.. doxygenclass:: sbody::NonlinearSystemSolver
   :members:
   :undoc-members:

.. doxygenclass:: sbody::DirectionMultiFunctionSolver
   :members:
   :undoc-members:

.. doxygenclass:: sbody::DoglegSolver
   :members:
   :undoc-members:

.. doxygenclass:: sbody::GaussNewtonSolver
   :members:
   :undoc-members:

.. doxygenclass:: sbody::LevenbergMarquardtSolver
   :members:
   :undoc-members:
