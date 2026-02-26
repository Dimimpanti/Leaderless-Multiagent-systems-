function Proj = buildReducedLaplacian(L, M)
    N = size(L,1);

    % Βάση του 1_N^⊥: οι στήλες του Qperp
    Qperp = null(ones(1,N));    % N×(N-1), ορθοκανονικές στήλες
    Q     = Qperp.';            % (N-1)×N

    reducedLaplacian = Q * L * Q.';   
    reducedLaplacian(abs(reducedLaplacian) < 1e-15) = 0;

    IM  = eye(M);
    KQ  = kron(Q,  IM);
    KQT = kron(Q.',IM);

    Proj.Nreduced         = N - 1;
    Proj.reducedLaplacian = reducedLaplacian;
    Proj.KQ               = KQ;
    Proj.KQT              = KQT;
    Proj.Q                = Q;
end
