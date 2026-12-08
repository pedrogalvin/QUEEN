# QUEEN
A novel high-performance quadrature rule for BEM formulations
R. Velázquez-Mata, A. Romero, J. Domínguez, A. Tadeu and P. Galvín have developed a MATLAB toolbox called QUEEN. The toolbox introduces a procedure that allows to compute the boundary integral equations by numerical quadratures. The methodology is based on the computation of weights for the quadrature rules by the solution of an underdetermined system of equations in the minimum norm. The equations are obtained from the Cauchy Principal Value of known integrals that include the shape functions evaluated at the quadrature points to increase the accuracy. The proposed method can be used for any element and shape function using only numerical integration.
QUEEN 1.x MATLAB toolbox is available for further researches. You can download the QUEEN 1.1 source file (April 11th 2022) here, and an example of the performance here. QUEEN 1.1 allows the evaluation of integrals involving singularities of type log(r) and 1/r. QUEEN 1.2 (January 25th 2023) is available here, and an example of its use here. This new version allows the computation of the Cauchy Principal Value or Hadamard Finite Part of integrals with singularities of the type log(r), 1/r and 1/r^2. QUEEN 1.3 (October 11th 2026) is available here, and an example of its use here. This new version allows the computation of the Cauchy Principal Value or Hadamard Finite Part of integrals with singularities of the type log(r), 1/r, 1/r^2 and 1/r^3. The proposed quadrature has been verified for singular kernels up to 1/r^6, with accuracy decreasing as the order of the singularity increases.

How to cite QUEEN Toolbox in a publication:  
@article{ij-eabe-velazquez22a,  
title = "A novel high-performance quadrature rule for BEM formulations",  
journal = "Engineering Analysis with Boundary Elements",  
volume = "140",  
pages = "607-617",  
year = "2022",  
issn = "0955-7997",  
doi = "https://doi.org/10.1016/j.enganabound.2022.04.036",  
author = "R. Vel\'azquez-Mata and A. Romero and J. Dom\'inguez and A. Tadeu and P. Galv\'in"}

@article{ij-eabe-velazquez26a, 
title = "A unified BEM approach for complex and degenerate geometries based on the Burton-Miller method", 
journal = "Engineering Analysis with Boundary Elements", 
volume = "182", 
pages = "106558",
year = "2026", 
issn = "0955-7997", 
doi = "https://doi.org/10.1016/j.enganabound.2025.106558", 
author = "A. Romero and Vel\'azquez-Mata and A. Tadeu adn P. Galv\'in"} 
