function [EMs, Abunds] = MAD_NMF_SimplexProj(X, k, MaxIter, Regs)
%
%
% Input:
%       X - nData x nVar matrix of data observations
%       k - The number of componets in the factor matrices
%       MaxIter - the maximum number of iterations
%       Regs - 2 x 1 matrix of constraint regularizers [a1, a2]
%
% Outputs:
%         EMs - k x nVar matrix of end member vectors
%         Adunds - nData x k matrix of abundances
%% Inputs checks, defaults and warnings

if nargin < 2
    error('HALS_NMF:Input', 'At least 2 inputs are required.');
end

if isempty(X)
    error('HALS_NMF:Data', 'No data provided.');
end

[nData, nVar] = size(X);

if k > nVar ||  rem(k,1) %check integer
    error('HALS_NMF:EM', 'Number of endmembers must be an integer between 1 and %d.', nVar);
end

if nargin < 3
    MaxIter = 1e3;
end

if nargin < 4
    Regs = [5, 0];
end

% Tolerances for stopping (N.B. these are relative tolerances)
eps = 1e-6;
sqrteps = sqrt(eps);
TolX = eps;
TolFun = eps;


%% The main function

% The regularization parameters
a1 = Regs(1); % Sum-to-one constraint on abundances
a2 = Regs(2); % Minimum distance constraint



% Initialize the matrices
% X is the data (nData nVar)
% A is the EM adundances (nData x nEnd)
% S is the endmembers (nEnd x nVar)
    
% SISAL initialization
S0 = SISAL(X, k);
S0(S0<0) = 0; % Remove negative values
S0 = S0./repmat(sum(S0,2), 1,nVar);% Sum-to-ones
A0 = Get_FCLS_quadprog(X, S0); % use FCLS to get the initial abundances  
% Assign the inital values to new matrices that are updated over the
% iterations
A = A0;
S = S0;

% Store the residuals for each iteration
tmp_resid = NaN(MaxIter, 1);
for Iter_ind = 1:MaxIter
    
    for k_ind = 1:k
        
        % Get the Sk, Ak, and Xk vectors
        Sk = S(k_ind, :);
        Ak = A(:, k_ind);
        if norm(Ak)^2 <= 0
            disp('Column of A is 0')
        end
        Xk = X - A*S + Ak*Sk;
                                 
        % Update Sk, the end members
        S_sum = sum(S,1) - Sk;
        % check whether QK is positive definite
        hessian = norm(Ak)^2 / (1-1/k);

        if a2 >= hessian
            error('Matrix is not symmetric positive definite')
        end


        %check whether QK is positive definite
        Qk = (2 * norm(Ak)^2 - 2 * a2 * (1-1/k))*eye(nVar);
        try 
           chol(Qk);
        catch ME
        error('Matrix is not positive definite')
        end

        if sum(Ak) <= 0
            error('The column of A is 0')
        end
        
        Sk = (Ak'*Xk - (a2/k)*S_sum) / (norm(Ak)^2 - a2*(1-1/k)) ;
        % Update Sk with the SimplexColProj function and add to S
        Sk = SimplexColProj(Sk'); % Project column of H onto the simplex
        Sk = Sk'; 
        S(k_ind,:) = Sk;
        
        % Update Ak, the abundaces
        A_sum = sum(A,2) - Ak;

        Ak = (Xk*Sk' + a1*(ones(nData,1) - A_sum)) / (norm(Sk).^2 + a1);
        % Update Sk with the maximum function and add to A
        Ak = max(0, Ak);
        A(:,k_ind) = Ak;
    end
    
    tmp_resid(Iter_ind) =  norm((A*S)-X,'fro');
    
    if Iter_ind > 1
        dA = max(max(abs(A-A0) / (sqrteps+max(max(abs(A0))))));
        dS = max(max(abs(S-S0) / (sqrteps+max(max(abs(S0))))));
        delta = max(dA, dS);
        
        if delta <= TolX
            break;
        elseif tmp_resid(Iter_ind)-tmp_resid(Iter_ind-1) <= TolFun*max(1,tmp_resid(Iter_ind))
            break;
        elseif Iter_ind == MaxIter
            break;
        end
        
    end
    
    % Update the old values
    S0 = S;
    A0 = A;
    
end


% Pick the solution with the smallest residual
% disp(sum(A, 2))

% Assign to the output variables and redo sum to one to remove rounding errors
EMs = S;
% Apply FCLS to ensure all constraints are met
Abunds = Get_FCLS_quadprog(X, EMs);
% Abunds = A;

