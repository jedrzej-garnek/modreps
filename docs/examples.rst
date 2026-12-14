Examples
========

Constructing a representation is similar to Magma's ``RModule`` command::

   from sage.all import GF, matrix
   from modreps import ModularRepresentation

   k = GF(3)
   A = matrix(k, [[1, 1], [0, 1]])
   B = matrix(k, [[1, 0], [0, 1]])
   M = ModularRepresentation([A, B])

The main methods mirror the common module operations::

   M.dimension()
   M.generators()
   M.is_indecomposable()
   summands = M.indecomposable_summands()

Summand matrices are written in bases found by the decomposition algorithm, so
the exact displayed matrices can differ from Magma.  The dimensions and
isomorphism classes of the summands are invariant.

The package also includes a loader for the transcript format used by the
provided example files::

   from modreps import load_magma_input

   M = load_magma_input("example1.txt")
   [N.dimension() for N in M.indecomposable_summands()]

Morphisms
---------

The matrix of a morphism acts on the right, with one row per source dimension
and one column per target dimension. The source and target use the same field
and the same ordering of algebra generators. This example uses the matrices
``A`` and ``B`` from the first example.

.. code-block:: python

   M = ModularRepresentation([A, B])
   f = M.morphism(M, A - B)
   K = f.kernel()
   I = f.image()
   C, projection = f.cokernel(certificate=True)
   assert K.dimension() == I.dimension() == C.dimension() == 1
   assert (f.matrix() * projection.matrix()).is_zero()

The optional certificate for ``kernel()`` or ``image()`` is the inclusion
morphism into the source or target, respectively. All three methods return a
zero-dimensional representation when the corresponding space is zero.

Tensor Products and Symmetric Powers
------------------------------------

The tensor product pairs generators by position and acts simultaneously on
both factors. The representations must have the same base field and the same
number of generators. Symmetric powers act on products of basis vectors by
substituting their images under each generator.

.. code-block:: python

   M = ModularRepresentation([A, B])
   T = M.tensor_product(M)
   S = M.symmetric_power(2)
   assert T.dimension() == 4
   assert S.dimension() == 3

The basis of ``S`` in this example is ordered as ``e0^2, e0*e1, e1^2``.
Degree zero gives a one-dimensional representation on which every generator
acts as the identity.
