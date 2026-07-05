// Copyright (c) 2026 Thomas Klietsch, all rights reserved.
//
// Licensed under the GNU Lesser General Public License, version 3.0 or later
//
// This program is free software: you can redistribute it and/or
// modify it under the terms of the GNU Lesser General Public License
// as published by the Free Software Foundation, either version 3 of
// the License, or ( at your option ) any later version.
//
// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.See the
// GNU Lesser General Public License for more details.
//
// You should have received a copy of the GNU Lesser General
// Public License along with this program.If not, see < https://www.gnu.org/licenses/>. 

#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <tuple>
#include <vector>

// Values less than this are considered to be zero
constexpr std::double_t EPSILON_ZERO = 1.e-14;

class Matrix {

private:

	std::uint32_t n_row{ 0 };
	std::uint32_t n_column{ 0 };

public:

	// Row major
	std::vector<std::vector<std::double_t>> cell{};

public:

	Matrix() {};

	// Square matrix
	Matrix(
		std::uint32_t const a_row_column
	)
		: n_row( a_row_column )
		, n_column( a_row_column )
	{
		if ( !n_row || !n_column ) {
			n_row = 0;
			n_column = 0;
		}
		cell = std::vector<std::vector<std::double_t>>( n_row, std::vector<std::double_t>( n_column, 0 ) );
	};

	// Rectangular matrix
	Matrix(
		std::uint32_t const a_row,
		std::uint32_t const a_column
	)
		: n_row( a_row )
		, n_column( a_column )
	{
		if ( !n_row || !n_column ) {
			n_row = 0;
			n_column = 0;
		}
		cell = std::vector<std::vector<std::double_t>>( n_row, std::vector<std::double_t>( n_column, 0 ) );
	};

	void set_row(
		std::uint32_t const row,
		std::vector<std::double_t> const& data
	) {
		if ( row >= n_row || ( data.size() != n_column ) )
			return;

		cell[row] = data;
	};

	void set_column(
		std::uint32_t const& column,
		std::vector<std::double_t> const& data
	) {
		if ( column >= n_column || ( data.size() != n_row ) )
			return;

		for ( std::uint32_t i{ 0 }; i < n_row; ++i )
			cell[i][column] = data[i];
	};

	// *** Operators

	bool operator == (
		Matrix const& right
	) const {
		if ( n_row != right.n_row || n_column != right.n_column )
			return false;

		for ( std::uint32_t i{ 0 }; i < n_row; ++i )
			for ( std::uint32_t j{ 0 }; j < n_column; ++j )
				if ( std::abs( cell[i][j] - right.cell[i][j] ) > EPSILON_ZERO )
					return false;

		return true;
	};

	std::vector<std::double_t> operator * (
		std::vector<std::double_t> const& value
	) const {
		if ( n_column != value.size() )
			return {};

		std::vector<std::double_t> y( n_column, 0 );

		for ( std::uint32_t i{ 0 }; i < n_row; ++i )
			for ( std::uint32_t j = 0; j < n_column; ++j )
				y[i] += cell[i][j] * value[j];

		return y;
	};

	Matrix operator * (
		Matrix const& value
	) const {
		if ( n_column != value.n_row )
			return {};

		Matrix M( n_column, value.n_row );

		for ( std::uint32_t i{ 0 }; i < n_row; ++i )
			for ( std::uint32_t j{ 0 }; j < value.n_column; ++j ) {
				std::double_t sum{ 0 };
				for ( std::uint32_t k{ 0 }; k < n_column; ++k )
					sum += cell[i][k] * value.cell[k][j];
				M.cell[i][j] = sum;
			}

		return M;
	};

	// Swap elements around matrix diagonal,
	// a mxn matrix becomes a nxm matrix.
	Matrix transpose() const {
		Matrix M( n_column, n_row );
		for ( std::uint32_t i{ 0 }; i < n_row; ++i )
			for ( std::uint32_t j{ 0 }; j < n_column; ++j )
				M.cell[j][i] = cell[i][j];
		return M;
	};

	// *** LU decomposition/factorisation

	// Unit upper triangular matrix
	// Prescott Durand Crout
	std::tuple<Matrix, Matrix> LU_Crout() const {
		if ( n_row != n_column ) {
			std::cout << "Error! Not a square matrix\n";
			return {};
		}

		if ( n_row < 3 ) {
			std::cout << "Error! Matrix is too small\n";
			return {};
		}

		if ( !is_diagonal_nonzero() ) {
			std::cout << "Error! Diagonal has zero value.\n";
			return {};
		}

		std::uint32_t const n = n_row;

		Matrix D( n );

		// Press, William H. (2007). Numerical Recipes
		for ( std::uint32_t i{ 0 }; i < n; ++i ) {
			for ( std::uint32_t j = i; j < n; ++j ) {
				std::double_t sum{ 0 };
				for ( std::uint32_t k{ 0 }; k < i; ++k )
					sum += D.cell[j][k] * D.cell[k][i];
				D.cell[j][i] = cell[j][i] - sum;
			}
			for ( std::uint32_t j = i + 1; j < n; ++j ) {
				std::double_t sum{ 0 };
				for ( std::uint32_t k{ 0 }; k < i; ++k )
					sum += D.cell[i][k] * D.cell[k][j];
				D.cell[i][j] = ( cell[i][j] - sum ) / D.cell[i][i];
			}
		}

		// Split into upper and lower, and set upper unit diagonal
		Matrix L{ D };
		Matrix U{ D };

		for ( std::uint32_t i{ 0 }; i < n; ++i )
			for ( std::uint32_t j{ 0 }; j < n; ++j ) {
				if ( i < j )
					L.cell[i][j] = 0;
				else if ( i > j )
					U.cell[i][j] = 0;
				else
					U.cell[i][i] = 1;
			}
		return { L, U };
	};

	// Unit lower triangular matrix
	std::tuple<Matrix, Matrix> LU_Doolittle() const {
		if ( n_row != n_column ) {
			std::cout << "Error! Not a square matrix\n";
			return {};
		}

		if ( n_row < 3 ) {
			std::cout << "Error! Matrix is too small\n";
			return {};
		}

		if ( !is_diagonal_nonzero() ) {
			std::cout << "Error! Diagonal has zero value.\n";
			return {};
		}

		std::uint32_t const n = n_row;

		Matrix D( n );

		for ( std::uint32_t i{ 0 }; i < n; ++i ) {
			for ( std::uint32_t j = i; j < n; ++j ) {
				std::double_t sum{ 0 };
				for ( std::uint32_t k{ 0 }; k < i; ++k )
					sum += D.cell[i][k] * D.cell[k][j];
				D.cell[i][j] = ( cell[i][j] - sum ); // not dividing by diagonals
			}
			for ( std::uint32_t j = i + 1; j < n; ++j ) {
				std::double_t sum{ 0 };
				for ( std::uint32_t k{ 0 }; k < i; ++k )
					sum += D.cell[j][k] * D.cell[k][i];
				D.cell[j][i] = ( cell[j][i] - sum ) / D.cell[i][i];
			}
		}

		// Split into upper and lower, and set lower unit diagonal
		Matrix L{ D };
		Matrix U{ D };

		for ( std::uint32_t i{ 0 }; i < n; ++i )
			for ( std::uint32_t j{ 0 }; j < n; ++j ) {
				if ( i < j )
					L.cell[i][j] = 0;
				else if ( i > j )
					U.cell[i][j] = 0;
				else
					L.cell[i][i] = 1;
			}
		return { L, U };
	};

	// André-Louis Cholesky
	// LU for symmetric matrix
	std::tuple<Matrix, Matrix> LU_Cholesky() const {
		if ( n_row != n_column ) {
			std::cout << "Error! Not a square matrix.\n";
			return {};
		}

		if ( n_row < 3 ) {
			std::cout << "Error! Matrix is too small\n";
			return {};
		}

		if ( !is_symmetric() ) {
			std::cout << "Error! Diagonal has zero value.\n";
			return {};
		}

		std::uint32_t const n = n_row;

		Matrix D( n );

		// Cholesky–Banachiewicz algorithm
		// for ( std::uint32_t i{ 0 }; i < n; ++i ) {
		// 	for ( std::uint32_t j{ 0 }; j <= i; ++j ) {
		// 		std::double_t sum{ 0 };
		// 		for ( std::uint32_t k{ 0 }; k < j; ++k )
		// 			sum += D.cell[i][k] * D.cell[j][k];
		// 		if ( i == j ) {
		// 			if ( sum > cell[i][i] )
		// 				return {};
		// 			D.cell[i][j] = std::sqrt( cell[i][i] - sum );
		// 		}
		// 		else {
		// 			if ( std::abs( D.cell[j][j] ) < EPSILON_ZERO )
		// 				return {};
		// 			D.cell[i][j] = ( cell[i][j] - sum ) / D.cell[j][j];
		// 		}
		// 	}
		// }

		// Cholesky–Crout algorithm
		for ( std::uint32_t i{ 0 }; i < n; ++i ) {
			for ( std::uint32_t j{ 0 }; j < i; ++j ) {
				std::double_t value = cell[i][j];
				for ( std::uint32_t k{ 0 }; k < j; ++k )
					value -= D.cell[i][k] * D.cell[j][k];
				D.cell[i][j] = value / D.cell[j][j];
			}
			std::double_t value = cell[i][i];
			for ( std::uint32_t j{ 0 }; j < i; ++j )
				value -= D.cell[i][j] * D.cell[i][j];
			if ( value < EPSILON_ZERO )
				return {};
			D.cell[i][i] = std::sqrt( value );
		}

		// Note: If extended to complex numbers,
		//   the transpose is also conjugate.
		return { D, D.transpose() };
	};

	// *** Solvers

	// Solve lower triangular matrix; L x = y
	std::vector<std::double_t> forward_substitute(
		std::vector<std::double_t> const& y ) const
	{
		std::vector<std::double_t> x( n_row, 0 );

		x[0] = y[0] / cell[0][0];
		for ( std::uint32_t i{ 1 }; i < n_row; ++i ) {
			// Sum of triangular row, except diagonal
			std::double_t sum{ 0 };
			for ( std::uint32_t j{ 0 }; j < i; ++j )
				sum += cell[i][j] * x[j];
			x[i] = ( y[i] - sum ) / cell[i][i];
		}
		return x;
	};

	// Solve upper triangular matrix; U x = y
	std::vector<std::double_t> back_substitute(
		std::vector<std::double_t> const& y ) const
	{
		std::vector<std::double_t> x( n_row, 0 );
		x[n_row - 1] = y[n_row - 1] / cell[n_row - 1][n_row - 1];
		for ( std::uint32_t i{ n_row - 1 }; i-- > 0;) {
			// Sum of triangular row, except diagonal
			std::double_t sum{ 0 };
			for ( std::uint32_t j{ i + 1 }; j < n_row; ++j )
				sum += cell[i][j] * x[j];
			x[i] = ( y[i] - sum ) / cell[i][i];
		}
		return x;
	};

	// *** Utility

	bool is_empty() const {
		return ( n_row == 0 ) | ( n_column == 0 );
	};

	// Check if all diagonal values are non-zero.
	// Returns false if any element is zero, or zero sized matrix
	bool is_diagonal_nonzero() const {
		if ( !n_row || !n_column )
			return false;

		std::uint32_t const n = std::min( n_row, n_column );
		for ( std::uint32_t i{ 0 }; i < n; ++i )
			if ( std::abs( cell[i][i] ) < EPSILON_ZERO )
				return false;

		return true;
	};

	// Check if matrix is symmetrix
	bool is_symmetric() const {
		if ( !n_row || !n_column || n_row != n_column )
			return false;

		for ( std::uint32_t i{ 0 }; i < n_row; ++i )
			for ( std::uint32_t j = i + 1; j < n_column; ++j )
				if ( std::abs( cell[i][j] - cell[j][i] ) > EPSILON_ZERO )
					return false;

		return true;
	};

	std::double_t determinant() const {
		if ( n_row != n_column ) {
			std::cout << "Error! Not a square matrix\n";
			return 0;
		}

		if ( n_row < 3 ) {
			std::cout << "Error! Matrix is too small\n";
			return 0;
		}

		std::uint32_t const n = n_row;

		// Copy matrix data
		auto A = this->cell;

		// Reduce to upper triangular matrix
		for ( std::uint32_t i{ 0 }; i < n - 1; ++i ) {
			if ( std::abs( A[i][i] ) < EPSILON_ZERO )
				return 0;
			for ( std::uint32_t j{ i + 1 }; j < n; ++j ) {
				std::double_t const factor = A[j][i] / A[i][i];
				for ( std::uint32_t k{ i }; k < n; ++k )
					A[j][k] -= A[i][k] * factor;
			}
		}

		// Product of diagonal is the determinant
		std::double_t det{ 1. };
		for ( std::uint32_t i{ 0 }; i < n; ++i )
			det *= A[i][i];

		return det;
	};

	void print() const {
		for ( std::uint32_t i{ 0 }; i < n_row; ++i ) {
			for ( std::uint32_t j{ 0 }; j < n_column; ++j )
				std::cout << cell[i][j] << ' ';
			std::cout << '\n';
		}
		std::cout << '\n';
	};

};
