%In the Welfare counterfactual, it may be the case that the global
%Lagrangian technique fails (due to a non-convexity in the constraint set
%which contains the optimum).  The flag nonconvex identifies these cases.
% This function uses an alternative algorithm that searches over the entire
% vector of C_{H,t} to find a local maximum, and then searches over alternative initial
%points

function [tau, gap, CH, info] = counterfactual_local_trade(Y, Ystar, delta, lambda, g, gstar, a, astar, sigma, theta, Wt, Wtstar, CH0, L_ends,trade,tradestar)
% Returns Home's Welfare change (%), Foreign's Welfare difference (should be zero) (%), and the C_{H,t} path.
% Wt= discounted weights of Home; Wtstar = discounted weights of Foreign
% Initial guess is Tx1 vector CH0

xmax = Y/(1 - a); % largest feasible Home consumption (C_H^\ast=0)
p = (theta - 1)/theta; %CES exponent
T = numel(Y); %length of sample

%We try three alternative starting points
% 1. CH0
% 2. The false global solution associated with lower Home welfare
% 3. The false global solution associated with higher Home welfare
% For each, the argument is converted to z such that CH=xmax/(1+e^-z)

%initialize initial z starting vectors
z0 = zeros(T, 3);
z0(:,1) = log(CH0./(xmax-CH0));              %argument CH0

for k = 1:2                                      
    for t = 1:T
        par = [delta(t), L_ends(k)*lambda(t), Y(t), Ystar(t), g(t), gstar(t), a, astar, sigma, theta,trade(t),tradestar(t)];
        ch = best_CH_trade(par);
        z0(t,k+1) = log(ch/(xmax(t)-ch));
    end
end

%set optimization options for fmincon
opts = optimoptions('fmincon','Algorithm','sqp','Display','off', ...
    'ConstraintTolerance',1e-12,'OptimalityTolerance',1e-10,'StepTolerance',1e-14, ...
    'MaxFunctionEvaluations',2e5,'MaxIterations',5000);


% initialize vector of controls at CH0
zbest = z0(:,1); 
% exit flag for best run (>0 if converges)
flag = 0;
% best will keep track of highest objective so far
best = -Inf; 

%bounds on choice set:
lb=-30;
ub=30;

%for each starting guess, maximize planner's objective
% with @foreign the W* constraint
for k = 1:3
    [z, fneg, flag_k] = fmincon(@(z) -planner(z), z0(:,k), [], [], [], [], ...
        lb*ones(T,1), ub*ones(T,1), @foreign, opts);
    [~, ceq] = foreign(z); %CEQ= (W*(z)/W*(data))^{1-sigma}-1
    if abs(ceq) < 1e-9 && -fneg > best
        flag=flag_k;
        best = -fneg; zbest = z; %update if constraint met and objective higher
    end
end

% compute C, C*, and CH at optimum
[C, Cstar, CH] = alloc(zbest);
% increase in W in cons equiv
tau = 100*(sum(Wt.*C.^(1-sigma))^(1/(1-sigma)) - 1);
% change in W* (should be zero)
gap = 100*(sum(Wtstar.*Cstar.^(1-sigma))^(1/(1-sigma)) - 1);
% convergence flag
info.flag = flag;

%objective (relative to data)
function v = planner(z)
    c = alloc(z);
    v = sum(Wt.*lambda.*c.^(1-sigma))/(1-sigma);
end

function [cin, ceq] = foreign(z)
    [~, cstar] = alloc(z);
    cin = [];
    ceq = sum(Wtstar.*cstar.^(1-sigma)) - 1;
end

function [c, cstar, ch] = alloc(z)
    ch  = xmax./(1+exp(-z));
    chstar = Y./(1+exp(z))/a./trade;
    den = astar*tradestar.*ch + delta.^theta.*chstar*(1-astar);
    cfstar = delta.^theta.*chstar.*Ystar./den;
    cf  = Ystar.*ch./den;
    c   = ((1-g).*ch.^p  + g.*cf.^p).^(1/p);
    cstar  = ((1-gstar).*cfstar.^p + gstar.*chstar.^p).^(1/p);
end

end
