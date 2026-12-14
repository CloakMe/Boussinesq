function [UUp,PUp,thetaVector,solutionNorms,tauVector,angl,sw_div]=...
    sol_ch_1d_v6(U,x,t,prmtrs,bt1,bt2,al,c,theta,finiteDiff,P)
% Newton's method for the stationary (x,t) problem
%
%   F1 = U*M' + L*(bt*U + P)                        = 0
%   F2 = btExt*U*M' + L*U - P + theta*al*bt*U.^2    = 0
%
% with L = -d^2/dx^2 and M = bt*d^2/dt^2. P is eliminated from F2,
%   P = btExt*U*M' + L*U + theta*al*bt*U.^2,
% which leaves one equation for U:
%
%   G(U) = U*M' + bt*L*U + btExt*L*U*M' + L*L*U + theta*al*bt*L*(U.^2) = 0,
%
% i.e.  bt*Utt - bt*Uxx - btExt*bt*Uxxtt + Uxxxx - theta*al*bt*(U^2)xx = 0.
% G is the same discrete operator as GetResidual('xte',...) with
% coefPhiSquare = al*theta: both ends in x and in t use even reflection
% (zero first derivative), as XDerivativeEvenFunctions2D / YDerivativeEvenFunctions2D do.
%
% Each iteration solves the exact (sparse) Jacobian system
%   J(U) dU = -G(U),   J = A + 2*theta*al*bt*kron(It,L)*diag(U(:)),
% followed by a backtracking line search on ||G||_inf.
%
% Anchor: every term of G is d^2/dx^2(..) or d^2/dt^2(..), so with zero-derivative
% boundaries the weighted sum w'*G(U) is 0 for every U (w = trapezoid weights in x
% and t). One equation is always redundant, J is singular, and the discrete solution
% is fixed only up to one degree of freedom (on an infinite domain u -> 0 fixes it).
% The redundant equation at the far-field node (x_end, t_1) is therefore replaced
% by the condition U(end,1) = its value in the initial guess.
%
% Fixed sides (prmtrs.fixedSides): U is held at the initial guess (Dirichlet) on the
% listed sides, and the equations there are dropped; no anchor is then needed.
% With a mirror at t_end, outgoing waves are reflected back, and Newton can converge
% to a different solution with a reflected wave. For the two-wave problem use
%   prmtrs.fixedSides = {'x_start', 'x_end', 't_end'};
% and keep the mirror at t_start (dU/dt = 0 at the collision time).
%
% Inputs used: prmtrs.btExt, prmtrs.eps (tolerance on ||G||_inf on the free nodes) and
% optionally
%   prmtrs.newtonIterMax  - maximum Newton iterations (default 30)
%   prmtrs.fixedSides     - cell array from {'x_start','x_end','t_start','t_end'}
%                           (default {}: mirror on all four sides + anchor node)
%   prmtrs.stepTol        - stop when ||dU||_inf < stepTol*||U||_inf, i.e. round-off
%                           level (default 1e-12)
% The input P (argument 11) is not needed, since P is recovered from U; it is
% accepted for compatibility.
%
% Outputs:
%   UUp, PUp       - solution and auxiliary function P
%   thetaVector    - theta at each iteration (constant)
%   solutionNorms  - struct: residualInfNorm, residualL2Norm (free nodes), UvsUpInfNorm
%                    (|dU|_inf per iteration), residualXteInfNorm (final check through
%                    GetResidual, on the free nodes)
%   tauVector      - line search step length lambda used at each iteration
%   angl           - zeros (kept for compatibility)
%   sw_div         - 1 if Newton did not reach prmtrs.eps, 0 otherwise

    bt = bt1/bt2;
    btExt = prmtrs.btExt;
    h = prmtrs.h;
    tTau = prmtrs.tTau;
    tol = prmtrs.eps;
    if(isfield(prmtrs, 'newtonIterMax'))
        iterMax = prmtrs.newtonIterMax;
    else
        iterMax = 30;
    end
    fixedSides = {};
    if(isfield(prmtrs, 'fixedSides'))
        fixedSides = prmtrs.fixedSides;
        if(ischar(fixedSides))
            fixedSides = {fixedSides};
        end
    end
    stepTol = 1e-12;
    if(isfield(prmtrs, 'stepTol'))
        stepTol = prmtrs.stepTol;
    end

    sx = length(x);
    st = length(t);
    if(any(size(U) ~= [sx st]))
        error('sol_ch_1d_v6: U must be length(x) x length(t), got %d x %d', size(U,1), size(U,2));
    end
    if(sx < length(finiteDiff.secondX) || st < length(finiteDiff.secondT))
        error('sol_ch_1d_v6: the grid needs at least %d nodes in x and %d nodes in t', ...
            length(finiteDiff.secondX), length(finiteDiff.secondT));
    end
    N = sx*st;

    % --- linear operators (even reflection at all four boundaries) ---------
    Dxx = sparse(GenerateBandDiagMatrix(finiteDiff.secondX, sx, 'dudxZero', 'dudxZero'));
    Dtt = sparse(GenerateBandDiagMatrix(finiteDiff.secondT, st, 'dudxZero', 'dudxZero'));
    L = -Dxx;
    M = bt*Dtt;
    Ix = speye(sx);
    It = speye(st);

    % vec(U*M') = kron(M,Ix)*u,  vec(L*U) = kron(It,L)*u,  vec(L*U*M') = kron(M,L)*u
    KL = kron(It, L);
    A = kron(M, Ix) + bt*KL + btExt*kron(M, L) + kron(It, L*L);
    gamma = theta*al*bt;

    jacobian = @(u) A + 2*gamma*KL*spdiags(u, 0, N, N);

    % fixed nodes: their equations are replaced by U = U0 (initial guess) there
    fixedMask = false(sx, st);
    for iSide = 1:numel(fixedSides)
        switch fixedSides{iSide}
            case 'x_start'
                fixedMask(1,:) = true;
            case 'x_end'
                fixedMask(end,:) = true;
            case 't_start'
                fixedMask(:,1) = true;
            case 't_end'
                fixedMask(:,end) = true;
            otherwise
                error('sol_ch_1d_v6: unknown side ''%s'', use x_start, x_end, t_start or t_end', ...
                    fixedSides{iSide});
        end
    end
    if(~any(fixedMask(:)))
        fixedMask(end,1) = true;     % anchor at node (x_end, t_1), vec index sx
    end
    fixedIdx = find(fixedMask(:));
    keep = double(~fixedMask(:));
    dropRow = spdiags(keep, 0, N, N);
    fixedRows = spdiags(1 - keep, 0, N, N);
    residual = @(u) keep.*(A*u + gamma*(KL*(u.^2)));   % G on the free nodes, 0 on fixed ones
    fprintf('Newton: %d fixed nodes (%s)\n', numel(fixedIdx), strjoin_sides(fixedSides));

    % --- Newton iterations --------------------------------------------------
    u = U(:);
    u0InfNorm = norm(u, inf);
    G = residual(u);
    resNorm = norm(G, inf);
    atRoundOff = false;

    residualInfNorm = zeros(1, iterMax+1);
    residualL2Norm = zeros(1, iterMax+1);
    UvsUpInfNorm = zeros(1, iterMax);
    tauVector = zeros(1, iterMax);
    residualInfNorm(1) = resNorm;
    residualL2Norm(1) = norm(G)*sqrt(h*tTau);

    fprintf('Newton  it %2d: ||G||_inf = %.4e\n', 0, resNorm);
    sw_div = 1;
    iter = 0;
    while(iter < iterMax)
        if(resNorm < tol)
            sw_div = 0;
            break;
        end
        iter = iter + 1;

        tic
        Jac = dropRow*jacobian(u) + fixedRows;
        du = Jac \ (-G);             % G is 0 on fixed rows, so du = 0 there
        solveTime = toc;
        if(norm(du, inf) < stepTol*norm(u, inf))
            fprintf('Newton step at round-off level after %d iterations (eps = %.1e not reachable)\n', ...
                iter-1, tol);
            iter = iter - 1;
            atRoundOff = true;
            break;
        end

        % backtracking line search (Armijo condition on ||G||_inf)
        lambda = 1;
        while(true)
            uNew = u + lambda*du;
            GNew = residual(uNew);
            resNew = norm(GNew, inf);
            if(resNew <= (1 - 1e-4*lambda)*resNorm || lambda < 1/64)
                break;
            end
            lambda = lambda/2;
        end

        if(~(resNew < resNorm))
            fprintf('Newton stalled at iteration %d: ||G||_inf = %.4e, line search could not decrease it.\n', ...
                iter, resNorm);
            iter = iter - 1;
            break;
        end

        u = uNew;
        G = GNew;
        resNorm = resNew;
        residualInfNorm(iter+1) = resNorm;
        residualL2Norm(iter+1) = norm(G)*sqrt(h*tTau);
        UvsUpInfNorm(iter) = lambda*norm(du, inf);
        tauVector(iter) = lambda;
        fprintf('Newton  it %2d: ||G||_inf = %.4e, ||dU||_inf = %.4e, lambda = %g, solve %.2fs\n', ...
            iter, resNorm, UvsUpInfNorm(iter), lambda, solveTime);
    end
    if(sw_div == 0 || resNorm < tol || atRoundOff)
        sw_div = 0;
        fprintf('Newton converged in %d iterations, ||G||_inf = %.4e\n', iter, resNorm);
    else
        fprintf('Newton did NOT converge: ||G||_inf = %.4e > eps = %.4e after %d iterations\n', resNorm, tol, iter);
    end
    if(norm(u, inf) < 1e-6*u0InfNorm)
        fprintf('Warning: Newton reached the trivial solution U = 0.\n');
        sw_div = 1;
    end

    % --- outputs ------------------------------------------------------------
    UUp = reshape(u, sx, st);
    PUp = btExt*UUp*M' + L*UUp + gamma*UUp.^2;   % F2 = 0

    thetaVector = theta*ones(1, iter);
    tauVector = tauVector(1:iter);
    angl = zeros(1, iter);
    xteResidual = GetResidual('xte', bt, btExt, c, UUp, al*theta, 0, zeros(size(UUp)), finiteDiff);
    xteResidual(fixedMask) = 0;      % fixed nodes do not solve the equation
    solutionNorms = struct( ...
        'residualInfNorm', {residualInfNorm(1:iter+1)}, ...
        'residualL2Norm',  {residualL2Norm(1:iter+1)}, ...
        'UvsUpInfNorm',    {UvsUpInfNorm(1:iter)}, ...
        'residualXteInfNorm', {max(abs(xteResidual(:)))});
    fprintf('check: ||GetResidual(''xte'')||_inf on free nodes = %.4e\n', solutionNorms.residualXteInfNorm);
end

function s = strjoin_sides(sides)
% 'x_start, x_end, t_end' or the anchor note when no side is fixed
    if(isempty(sides))
        s = 'mirror on all sides, anchor at (x_end, t_1)';
        return;
    end
    s = sides{1};
    for i = 2:numel(sides)
        s = [s ', ' sides{i}]; %#ok<AGROW>
    end
end
