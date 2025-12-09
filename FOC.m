


function f = FOC(x, par)
    % Unpacking things
    d = par(1);
    l = par(2);
    Y = par(3);
    Y_s = par(4);
    g = par(5);
    g_s = par(6);
    a = par(7);
    a_s = par(8);
    sigma = par(9);
    theta = par(10); 
    p = (theta - 1)/theta;
    
    % Rewriting everything in terms of x
    c_h = x; %CH
    c_f_s = (a/(Y-(1-a)*c_h)+(1-a_s)/a_s*d^theta/c_h)^(-1)*d^theta*Y_s/(a_s*c_h); %CF*
    c_h_s = (Y-(1-a)*c_h)/a; %CH*
    c_f = (Y_s-(1-a_s)*c_f_s)/a_s; %CF
    c = ((1-g)*c_h^p+g*c_f^p)^(1/p); %C
    c_s = ((1-g_s)*c_f_s^p+g_s*c_h_s^p)^(1/p); %C*
    b = [0; 0; g_s*c_s^(1-sigma)*(c_h_s/c_s)^p; (1-g_s)*c_s^(1-sigma)*(c_f_s/c_s)^p]; %(lambda nu nu* eta) = M\b
    M = [(1-g)*c^(1-sigma)*(c_h/c)^p -(1-a)*c_h 0 1;
        g*c^(1-sigma)*(c_f/c)^p 0 -a_s*c_f -1;
        0 a*c_h_s 0 1;
        0 0 (1-a_s)*c_f_s -1];
    r = M\b;
    lambda = r(1); 
    penalty = 1+10^9*((c_f_s<0)+(c_h_s<0)+(c_f<0)+(imag(lambda)~=0)); %penalty for negative values 
    
    % The final function
    f = penalty*abs(lambda-l); %difference between true value of lambda and solution for a given CH
end
