
#include <cmath>
#include <iostream>

#include "./matrix.hpp"

int main(
	[[maybe_unused]] int argc,
	[[maybe_unused]] char* argv[]
) {
	Matrix M( 3 );
	M.set_row( 0, { 8, -1, 3 } );
	M.set_row( 1, { -1, 4, 2 } );
	M.set_row( 2, { 3, 2, 5 } );

	std::double_t const determinant = M.determinant();
	std::cout << "Matrix determinant: " << determinant << "\n\n";

	if ( std::abs( determinant ) > EPSILON_ZERO ) {

		std::vector<std::double_t> const y{ 5, 2, -1 };

		std::cout << "*** Solve using Cholesky\n\n";

		auto const [L, U] = M.LU_Cholesky();

		if ( !L.is_empty() && !U.is_empty() && M == ( L * U ) ) {
			std::cout << "Lower triangular matrix\n";
			L.print();
			std::cout << "Upper triangular matrix\n";
			U.print();

			// M x = (L U) x = L (U x) = y
			// Solve L a = y, with forward substitution
			// Solve U x = a, with backward substitution
			auto a = L.forward_substitute( y );
			auto x = U.back_substitute( a );

			// Output solution
			if ( x.size() ) {
				std::cout << "Solution:\n";
				for ( std::uint32_t i{ 0 }; i < x.size(); ++i )
					std::cout << " x[" << i + 1 << "] = " << x[i] << '\n';

				std::cout << "\nVerify solution:\n";
				auto const y_test = M * x;
				for ( std::uint32_t i{ 0 }; i < x.size(); ++i )
					std::cout << " y[" << i + 1 << "] = " << y[i] << " equal to " << y_test[i] << '\n';
			}
			else {
				std::cout << "Substitution error! No solution\n";
			}
		}
		else {
			std::cout << "Invalid decomposition! No solution\n";
		}
	}
	else {
		std::cout << "Zero determinant! No solution.\n";
	}

	return EXIT_SUCCESS;
};
