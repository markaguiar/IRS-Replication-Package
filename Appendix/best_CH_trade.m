function CH = best_CH_trade(par)
% Given an inverse lagrange multipler on Foreign's welfare L, the objective
% in each period is to find C_H that maximizes L*U(C)+u(C*) subject to the 
%resource conditions and the delta wedge.  
delta = par(1); %static wedge
L = par(2); %candidate multiplier
Y = par(3); %Y_C
Ystar = par(4); %Y_C^\ast
g=par(5); %gamma
gstar= par(6); %gamma^\ast
a = par(7); %alpha_C
astar=par(8); %alpha_C^\ast
sigma = par(9);
theta = par(10); 
t = par(11); %Home trade cost
tstar= par(12); %Foreign trade cost

xmax = Y/(1 - a); % largest feasible Home consumption (C_H^\ast=0)
p = (theta - 1)/theta; %CES exponent


%Create a 1201 x 1 grid for C_H indexed by z: C_H= xmax/(1+e^{-z})
% This bounds C_H between just above zero and just below xmax.
z = linspace(-30, 30, 1201)';           
%Brute force max: Compute objective at each grid point; k is the index of the maximum
[~, k] = max(objective(z));             
%Zero in on points near grid's global max:
lo = z(max(k-1,1)); hi = z(min(k+1,numel(z)));
%Find true max between these points
zbest = fminbnd(@(zz) -objective(zz), lo, hi, optimset('TolX',1e-13)); 

%Optimal C_H:
CH = xmax/(1+exp(-zbest));

%This function evaluates the Lagrangian at vector zz
function V = objective(zz) 
    ch = xmax./(1+exp(-zz)); %get CH from grid 
    %a*tau*C_H^\ast = Y-(1-a)C_H= Y-(1-a)xmax/(1+e^-zz)= 
    % Y-(1-a)Y/(1-a)*1/(1+e^-z) = Y(e^-z/(1+e^-z) = Y/(1+e^z) 
    chstar= Y./(1+exp(zz))/a/t; % get C_H^\ast

    %From Y^\ast resource constraint: Y*= (1-astar) CFstar +astar*taustar* CF
    %From static wedge: CFstar=delta^theta CHstar*CF/CH
    %To solve for CFstar and CF:
    den = astar*tstar*ch + delta^theta*chstar*(1-astar); 
    cfstar = delta^theta*chstar*Ystar./den;      
    cf  = Ystar*ch./den;  
    c   = ((1-g)*ch.^p  + g*cf.^p).^(1/p);   %Home aggregator C
    cstar  = ((1-gstar)*cfstar.^p + gstar*chstar.^p).^(1/p); %Foreign aggregator C*
    V   = (L*c.^(1-sigma) + cstar.^(1-sigma))/(1-sigma);
    end
end
