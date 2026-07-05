##### Introduction

Solving square matrices, $Mx=y$, using LU decomposition. Unlike Gauss-Jordan elimination, the LU matrices can be reused to solve multiple variations of $y$.

A matrix is decomposed into two triangular matrices, an upper and lower.

$$\begin{bmatrix}M_{11}&M_{12}&M_{13}\cr{M_{21}}&M_{22}&M_{23}\cr{M_{31}}&M_{32}&M_{33}\end{bmatrix}=\begin{bmatrix}L_{11}&0&0\cr{L_{21}}&L_{22}&0\cr{L_{31}}&L_{32}&L_{33}\end{bmatrix}\begin{bmatrix}U_{11}&U_{12}&U_{13}\cr{0}&U_{22}&U_{23}\cr{0}&0&U_{33}\end{bmatrix}$$

Three LU methods are available.

- Crout: Unit upper diagonal, $U_{ii}=1; i=1,2,...,n$
- Doolittle: Unit lower diagonal, $L_{ii}=1; i=1,2,...,n$
- Cholesky: Used on symmetric matrices, $M_{ij}=M_{ji}; i,j=1,2...,n$

After decompostion of a matrix, $M=LU$, a solution to $Mx=y$ is found through substitution of the LU matrices, which (trivially) solves; $La=y$ and $Ux=a$.

##### Usage

Solving a symmetric 3x3 matrix (with no error checking):

	Matrix M( 3 );
	M.set_row( 0, { 8, -1, 3 } );
	M.set_row( 1, { -1, 4, 2 } );
	M.set_row( 2, { 3, 2, 5 } );

	std::vector<std::double_t> const y{ 5, 2, -1 };

	// Decompose
	auto const [L, U] = M.LU_Cholesky();

	// Solve using substitution
	auto const a = L.forward_substitute( y );
	auto const x = U.back_substitute( a );
	for ( std::uint32_t i{ 0 }; i < x.size(); ++i )
		std::cout << " x[" << i + 1 << "] = " << x[i] << '\n';

Output:

	x[1] = 1.54667
	x[2] = 1.81333
	x[3] = -1.85333

##### Requirement

C++17
