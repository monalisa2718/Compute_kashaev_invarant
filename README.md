# Compute_kashaev_invarant
This is a C++ program to compute Kashaev's  invariant for four-dimensional closed oriented manifold. To execute this program, you need to install Regina, FLINT and Eigen package.
# What does this program do?
This program enumerates all permitted colorings by \(mathbb{Z}/N\mathbb{Z}\) by the following procedures.
1. Let `Triangulation<4> T` be a triangulation of 4-manifold to compute. This program change the local ordering of each 4-simplex's vertices so that the gluing maps preserve the induced vertex orderings.
2. Construct the matrix `MatrixXi K` which represents the coloring condition, i.e. let `VectorXi c` be a vector whose elements are \(1,2,...,N\) and whose dimension equals the number of three simplices of `Triangulation<4> T`, `K*c = 0` means that the coloring represented by `c` satisfies the Kashaev's coloring condition.
3. Transform `K` to smith normal form (which is generalization of diagonalization) and enumerate the basis of kernel of `K`. Also show the computed Smith normal for.
4. Enumerate all elements of the kernel and its coordinates with respect to the basis and show them.
5.  Calculate weights of each coloring and Kashaev's invariant. Also show them.
