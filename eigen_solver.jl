#=
Solver for A * Phi = (1/k) * M * Phi
=#

module eigen_solver

using LinearAlgebra
using SparseArrays

export solve_k


function solve_k(A, M; w = 1.85, tol = 1e-5, max_iter = 2000)
    #=
    Largest k and its flux, with one relaxation sweep per update of k.

    :param A: sparse loss matrix
    :param M: sparse fission matrix
    :param w: relaxation factor. 1 is Gauss-Seidel, 1 < w < 2 over-relaxes (SOR)
    :param tol: stop when the relative changes of k and Phi are below this
    :param max_iter: give up after this many iterations
    :return: k, Phi
    =#
    # Splitting A = L + U
    D = Diagonal(A)
    L = LowerTriangular(tril(A, -1) + D/w)
    U = triu(A, 1) + (1 - 1/w)*D

    Phi = ones(size(A, 1))
    Phi_new = similar(Phi)
    MPhi = M*Phi
    k = 1.0
    for iter = 1:max_iter
        # Phi_new = L \ (MPhi/k - U*Phi), without allocating
        Phi_new .= MPhi ./ k
        mul!(Phi_new, U, Phi, -1, 1)
        ldiv!(L, Phi_new)

        source = sum(MPhi)
        mul!(MPhi, M, Phi_new)
        k_new = k * sum(MPhi)/source

        k_conv = abs(k_new/k - 1)
        Phi .-= Phi_new
        Phi_conv = norm(Phi)/norm(Phi_new)
        Phi, Phi_new, k = Phi_new, Phi, k_new
        iter % 50 == 0 && println("Iteration $iter: k = $k, flux change = $Phi_conv")
        if k_conv < tol && Phi_conv < tol
            println("Converged after $iter iterations: k = $k")
            return k, Phi
        end
    end
    error("Not converged after $max_iter iterations")
end

end # module
