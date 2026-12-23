function Abunds = Get_FCLS_quadprog(X, E)

    [nData, nVar] = size(X);
    nEnd = size(E, 1);

    if size(E, 2) ~= nVar
        error('X and E must have the same number of variables.');
    end

    M = E';
    H = 2 * (M' * M);

    Abunds = zeros(nData, nEnd);

    options = optimoptions('quadprog', 'Display', 'off');

    for ii = 1:nData
        r = X(ii, :)';

        % quadprog minimizes 0.5*a'*H*a + f'*a
        f = -2 * M' * r;

        % Constraints: sum(a) = 1 and a >= 0
        Aeq = ones(1, nEnd);
        beq = 1;
        lb = zeros(nEnd, 1);

        [a, ~, exitflag,output] = quadprog( ...
            H, f, [], [], Aeq, beq, lb, [], [], options);

        if exitflag <= 0
            error('quadprog did not converge for observation %d.', ii);
        end

        Abunds(ii, :) = a';
    end
end