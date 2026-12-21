function I = mutinfo(rho)
	%% Mutual information of the bipartite state rho
	%
	%  I = mutinfo(rho)
	%
	%  I(A:B) = S(ρ_A) + S(ρ_B) - S(ρ) == S( ρ || ρ_A ⊗ ρ_B )
	%
	%  where ρ_A = trace_B ( ρ ), ρ_B = trace_A ( ρ ) are the reduced states
	%  of the two subsystems, computed here with qclab.math.marginals (which
	%  assumes a bipartition in two factors of equal dimension, ordered as in
	%  kron(A,B)), and S(ρ) denotes the von Neumann entropy of ρ.
	%
	%  Copyright: Gabriele Bellomia, 2025-2026
	%
	%  See also: qclab.eentropy, qclab.math.marginals

	if not(qclab.math.is_rdm(rho))
		warning("The argument is not a well defined density matrix")
	end

	[rho_A, rho_B] = qclab.math.marginals(rho);

	S = qclab.eentropy(rho);
	A = qclab.eentropy(rho_A);
	B = qclab.eentropy(rho_B);
	I = A + B - S;

end
