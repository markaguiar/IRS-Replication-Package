


%[M,M*,Psi,Y,Y*,gamma,gamma*,alpha,alpha*,sigma,theta]


function f = EQM(x, par)
    % Unpacking parameters
    M = par(1);
    M_s = par(2);
    Psi = par(3);
    Y = par(4);
    Y_s = par(5);
    g = par(6);
    g_s = par(7);
    a = par(8);
    a_s = par(9);
    sigma = par(10);
    theta = par(11); 
    p = theta/(1-theta);
    
    % Computation
    W = x; %PPI-RER
    Q = (((1-g_s)*(M*W)^(1-theta)+g_s*(M*M_s)^(1-theta))/(1-g+g*(M*W)^(1-theta)))^(1/(1-theta)); %CPI-RER
    CC = (Psi*Q/M)^(1/sigma); %C/C*
    X1 = (1-a)*(1-g+g*(M*W)^(1-theta))^p*CC+a*((1-g_s)*(M*M_s)^(theta-1)*(M*W)^(1-theta)+g_s)^p; %numerator
    X2 = (1-a_s)*(1-g_s+g_s*(M*M_s)^(1-theta)*(M*W)^(theta-1))^p+a_s*((1-g)*(M*W)^(theta-1)+g)^p*CC; %denominator
    YY = X1/X2; %implied Y/Y* for markets to clear

    penalty = 1+10000*(W<0); %penlty for negative values 
    f = penalty*abs(log(Y/Y_s/YY)); %difference between true value of lambda and solution for a given CH
end
