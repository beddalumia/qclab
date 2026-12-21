function [rhoA, rhoB] = marginals(rho)
	%% Partial traces of a bipartite density matrix in kron(A,B) ordering
	%
	%  [rhoA, rhoB] = marginals(rho)
	%
	%  rho is N x N with N = Nr^2 and row index r = b + (a-1)*Nr, i.e. the
	%  ordering produced by kron(A,B): the A index is the slow one and the
	%  B index the fast one. rhoA = Tr_B(rho), rhoB = Tr_A(rho).
	%
	%  Note: wrote by Claude Fable 5.1 (Anthropic)

	N  = size(rho,1); Nr = round(sqrt(N));
	if Nr^2 ~= N
		error("The density matrix dimension is not a perfect square!")
	end
	R = reshape(rho, [Nr Nr Nr Nr]);   % R(b,a,b',a')
	rhoA = zeros(Nr); rhoB = zeros(Nr);
	for a = 1:Nr
		for ap = 1:Nr
			for b = 1:Nr
				rhoA(a,ap) = rhoA(a,ap) + R(b,a,b,ap);
			end
		end
	end
	for b = 1:Nr
		for bp = 1:Nr
			for a = 1:Nr
				rhoB(b,bp) = rhoB(b,bp) + R(b,a,bp,a);
			end
		end
	end
	% remove round-off anti-hermitian parts
	rhoA = (rhoA + rhoA')/2;
	rhoB = (rhoB + rhoB')/2;

end
