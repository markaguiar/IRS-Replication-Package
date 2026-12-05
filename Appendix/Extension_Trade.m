tic
clear

%load data
run('../Data_Setup.m')
gamma0 = gamma; %base-year import share

%% TRADE COSTS
tau_hat = 0.94*ones(N,2); %exogenous common trend in trade costs 
gamma_theta_hat = 0.79^(1/theta)*ones(N,2); %exogenous common trend in gamma's
tau = reshape(tau_hat,1,N,2).^reshape((T0-(1:T0))/(T0-1),T0,1,1); %interpolations
gamma = reshape(gamma0,1,N,2).*reshape(gamma_theta_hat,1,N,2).^reshape((T0-(1:T0))/(T0-1),T0,1,1); %interpolations


%% ALLOCATION
H = 2000;
kk = 10; 
EPS = NaN(T,N,H);
for i = 1:N
    for t = 1:T
        for ii = 1:H
            AHH = kk*ii/H;
            AHF = (Y_hat(t,i,1)-(1-alpha(i,1))*AHH)/alpha(i,1)/tau(t,i,1);
            AFH = ((A_hat(t,i,1)^((theta-1)/theta)-(1-gamma(t,i,1))*AHH^((theta-1)/theta))/gamma(t,i,1))^(theta/(theta-1));
            AFF = (Y_hat(t,i,2)-alpha(i,2)*tau(t,i,2)*AFH)/(1-alpha(i,2));
            EPS(t,i,ii) = log(A_hat(t,i,2)^((theta-1)/theta)/((1-gamma(t,i,2))*AFF^((theta-1)/theta)+gamma(t,i,2)*AHF^((theta-1)/theta)));
        end
    end
end
EPS(imag(EPS)~=0) = NaN;
EPS_ind = sum((EPS>0),3).*sum((EPS<0),3)>0;
Sample = ones(N,1); %select countries
Sample(sum(EPS_ind,1)<T) = 0; %exclude countries w/ no solution in some periods
% sol = sum(EPS_ind,'all')/T/N;
% 
% sum(Sample) %# of countries in sample
% sum(Sample.*wty) %share of total GDP in sample


ii = H/kk; %point where AHH=1 in base year
dEPS_sign = sign(EPS(T0,:,ii+1)-EPS(T0,:,ii-1))'; %sign of derivative of EPS at AHH=1
SS = NaN(T,N,2); 
AHH_guess = NaN(T,N); 
for i = 1:N
    for t = 1:T
        if EPS_ind(t,i)==1
            SS(t,i,1) = find(EPS(t,i,:)<0,1,'first'); %find sign switches
            SS(t,i,2) = find(EPS(t,i,:)<0,1,'last');
            if dEPS_sign(i)>0
                AHH_guess(t,i) = kk*(SS(t,i,2)+1)/H; %initial guess for AHH
            elseif dEPS_sign(i)<0
                AHH_guess(t,i) = kk*(SS(t,i,1)-1)/H;
            end
        end
    end
end

Aii_hat = ones(T,4,N);
%w = 0.5;
options = optimoptions('fsolve','display','none','FunctionTolerance',0.1^15,'OptimalityTolerance',0.1^15,'StepTolerance',0.1^15);
J = [T0+1:T T0-1:-1:1];
for j = 1:T-1
    t = J(j); %period
    for i = 1:N
        if EPS_ind(t,i) == 1
            Aii_hat(t,1,i) = fsolve(@(x) log(A_hat(t,i,2)^((theta-1)/theta)/(((1-gamma(t,i,2))*((Y_hat(t,i,2)-alpha(i,2)*tau(t,i,2)*(((A_hat(t,i,1)^((theta-1)/theta)-(1-gamma(t,i,1))*x^((theta-1)/theta))/gamma(t,i,1))^(theta/(theta-1))))/(1-alpha(i,2)))^((theta-1)/theta)+gamma(t,i,2)*((Y_hat(t,i,1)-(1-alpha(i,1))*x)/alpha(i,1)/tau(t,i,1))^((theta-1)/theta)))),AHH_guess(t,i),options); %solve for AHH, AFH, AHF, AFF
            Aii_hat(t,2,i) = ((A_hat(t,i,1)^((theta-1)/theta)-(1-gamma(t,i,1))*Aii_hat(t,1,i)^((theta-1)/theta))/gamma(t,i,1))^(theta/(theta-1));
            Aii_hat(t,3,i) = (Y_hat(t,i,1)-(1-alpha(i,1))*Aii_hat(t,1,i))/alpha(i,1)/tau(t,i,1);
            Aii_hat(t,4,i) = (Y_hat(t,i,2)-alpha(i,2)*tau(t,i,2)*Aii_hat(t,2,i))/(1-alpha(i,2));
        end
    end
end
Aii_hat = (abs(imag(Aii_hat))<0.1^5).*real(Aii_hat)+(abs(imag(Aii_hat))>0.1^5).*Aii_hat; %get rid of tiny imaginary values
Aii_hat(repmat(reshape(EPS_ind,T,1,N),1,4,1)==0) = NaN;

AtoC(:,1:2,:) = repmat(reshape(C_hat(:,:,1)./A_hat(:,:,1),T,1,N),1,2,1); %convertion ratios 
AtoC(:,3:4,:) = repmat(reshape(C_hat(:,:,2)./A_hat(:,:,2),T,1,N),1,2,1);
Cii_hat = Aii_hat.*AtoC; %[CH CF CH* CF*]

delta = reshape(gamma(T0,:,1).*gamma(T0,:,2)./(1-gamma(T0,:,1))./(1-gamma(T0,:,2)),N,1).*(1-alpha_c(:,1)).*(1-alpha_c(:,2))./alpha_c(:,1)./alpha_c(:,2); %base-year delta
YC_hat(:,:,1) = (1-repmat(alpha_c(:,1)',T,1)).*reshape(Cii_hat(:,1,:),T,N)+repmat(alpha_c(:,1)',T,1).*tau(:,:,1).*reshape(Cii_hat(:,3,:),T,N); %keep output unchanged (corrected for I+G)
YC_hat(:,:,2) = (1-repmat(alpha_c(:,2)',T,1)).*reshape(Cii_hat(:,4,:),T,N)+repmat(alpha_c(:,2)',T,1).*tau(:,:,2).*reshape(Cii_hat(:,2,:),T,N);

%% IMPLIED TRADE DYNAMICS
Gamma(:,:,1) = gamma(:,:,1).*(reshape(Aii_hat(:,2,:),T,N)./A_hat(:,:,1)).^((theta-1)/theta); %implied import shares 
Gamma(:,:,2) = gamma(:,:,2).*(reshape(Aii_hat(:,3,:),T,N)./A_hat(:,:,2)).^((theta-1)/theta);
Alpha(:,:,1) = repmat(alpha(:,1)',T,1).*tau(:,:,1).*reshape(Aii_hat(:,3,:),T,N)./Y_hat(:,:,1); %implied export shares
Alpha(:,:,2) = repmat(alpha(:,2)',T,1).*tau(:,:,2).*reshape(Aii_hat(:,2,:),T,N)./Y_hat(:,:,2);
% Alpha_c(:,:,1) = repmat(alpha_c(:,1)',T,1).*tau(:,:,1).*reshape(Cii_hat(:,3,:),T,N)./YC_hat(:,:,1); %implied export shares for consumption
% Alpha_c(:,:,2) = repmat(alpha_c(:,2)',T,1).*tau(:,:,2).*reshape(Cii_hat(:,2,:),T,N)./YC_hat(:,:,2);
% TR_cor = NaN(N,4);
% for i = 1:N
%     if sum(EPS_ind(:,i))>10
%         TR = cov([GAMMA(:,i,1) Gamma(:,i) ALPHA(:,i,1) Alpha(:,i)],'omitrows');
%         TR_cor(i,1) = TR(1,2)/sqrt(TR(1,1)*TR(2,2)); %cor of gamma in levels: data vs. model
%         TR_cor(i,2) = TR(3,4)/sqrt(TR(3,3)*TR(4,4)); %cor of alpha in levels: data vs. model
%         TR = cov(diff([GAMMA(:,i,1) Gamma(:,i) ALPHA(:,i,1) Alpha(:,i)],1),'omitrows');
%         TR_cor(i,3) = TR(1,2)/sqrt(TR(1,1)*TR(2,2)); %cor of gamma in diff: data vs. model
%         TR_cor(i,4) = TR(3,4)/sqrt(TR(3,3)*TR(4,4)); %cor of alpha in diff: data vs. model
%     end
% end
% TR_cor = [TR_cor; mean(TR_cor,1,'omitnan'); median(TR_cor,1,'omitnan')]; %mean and median values
% 
% EXtoIM = EX./IM; %exports-to-imports in the data (values)
% EXtoIM_hat = EXtoIM./repmat(EXtoIM(T0,:),T,1); %convert into index
% EXtoIM_hat(:,:,2) = Aii_hat(:,3,:)./Aii_hat(:,2,:); %exports-to-imports in the model (in units of absorption)
% EXtoIM_hat(:,:,3) = Cii_hat(:,3,:)./Cii_hat(:,2,:); %exports-to-imports in the model (in units of consumption)
% YY_hat(:,:,1) = Y_hat(:,:,1)./Y_hat(:,:,2); %Y-to-Y* ratio (unadjusted for I+G)
% YY_hat(:,:,2) = YC_hat(:,:,1)./YC_hat(:,:,2); %Y-to-Y* ratio (adjusted for I+G)
% Trade_corr = zeros(N,6);
% for i = 1:N
%     X = log([reshape(EXtoIM_hat(:,i,:),T,3) reshape(YY_hat(:,i,:),T,2)]); %EX/IM in data, for ABS, for C, Y/Y* raw and adjusted for I+G
%     dX = diff(X,1); %take first differences
%     dXcor = corr(dX); %correlation matrix
%     Trade_corr(i,:) = [dXcor(1,4) dXcor(1,5) dXcor(2,4) dXcor(2,5) dXcor(3,4) dXcor(3,5)]; 
% end
% Trade_table = table(Trade_corr(:,1),Trade_corr(:,3),Trade_corr(:,6),'RowNames',ID,'VariableNames',{'YY,EX/IM','YY,EX/IM_abs','YY_adj,EX/IM_con'}); 



%% LAGRANGE MULTIPLIERS
G_hat = gamma(:,:,1).*gamma(:,:,2)./(1-gamma(:,:,1))./(1-gamma(:,:,2))./repmat(gamma0(:,1)',T,1)./repmat(gamma0(:,2)',T,1).*repmat(1-gamma0(:,1)',T,1).*repmat(1-gamma0(:,2)',T,1); %demand shifters in marginal utilities
Delta_hat = G_hat./tau(:,:,1)./tau(:,:,2).*reshape((Cii_hat(:,1,:).*Cii_hat(:,4,:)./Cii_hat(:,2,:)./Cii_hat(:,3,:)).^(1/theta),T,N); %delta wedge (relative to base year)

LM = NaN(T,N,4); 
MRT = NaN(T,N); 
for t = 1:T
    for i = 1:N
        M1 = [-(1-gamma(t,i,1))*C_hat(t,i,1)^(1/theta-sigma)*Cii_hat(t,1,i)^((theta-1)/theta) (1-alpha_c(i,1))*Cii_hat(t,1,i) 0 -1;
            -gamma(t,i,1)*C_hat(t,i,1)^(1/theta-sigma)*Cii_hat(t,2,i)^((theta-1)/theta) 0 alpha_c(i,2)*tau(t,i,2)*Cii_hat(t,2,i) 1;
            0 alpha_c(i,1)*tau(t,i,1)*Cii_hat(t,3,i) 0 1;
            0 0 (1-alpha_c(i,2))*Cii_hat(t,4,i) -1]; %M1*(lambda nu nu* eta)=M2
        M2 = [0; 0; gamma(t,i,2)*C_hat(t,i,2)^(1/theta-sigma)*Cii_hat(t,3,i)^((theta-1)/theta); (1-gamma(t,i,2))*C_hat(t,i,2)^(1/theta-sigma)*Cii_hat(t,4,i)^((theta-1)/theta)]; %M1*(lambda nu nu* eta)=M2
        LM(t,i,:) = M1\M2;
        MRT(t,i) = (alpha_c(i,1)*tau(t,i,1)*Cii_hat(t,3,i)/C_hat(t,i,2)*LM(t,i,2)+(1-alpha_c(i,2))*Cii_hat(t,4,i)/C_hat(t,i,2)*LM(t,i,3))/((1-alpha_c(i,1))*Cii_hat(t,1,i)/C_hat(t,i,1)*LM(t,i,2)+alpha_c(i,2)*tau(t,i,2)*Cii_hat(t,2,i)/C_hat(t,i,1)*LM(t,i,3)); %planner's MRT (RER)
    end
end
Eta = LM(:,:,4); %eta
%Eta_hat = Eta./repmat(Eta(T0,:),T,1); %eta index
Lambda = LM(:,:,1); %lambda
Lambda_hat = Lambda./repmat(Lambda(T0,:),T,1); %lambda index 
MRT_hat = MRT./repmat(MRT(T0,:),T,1); %planner's MRT index
MRS_hat = (C_hat(:,:,1)./C_hat(:,:,2)).^sigma; %MRS index



%% BACKUS-SMITH REVISITED 
Psi_hat = MRS_hat./Q_hat(:,:,2); %BS wedge
dPsi = diff(log(Psi_hat),1); %log-changes in BS wedge
dQ = diff(log(Q_hat(:,:,2)),1); %log-changes in RER (GDP-weighted)
dQusd = diff(log(Q_hat(:,:,1)),1); %log-changes in RER (against USD)
dQusd(:,id_US) = 0; %correct US values
dC = diff(log(C_hat),1); %log changes in consumption
dYC = diff(log(YC_hat),1); %log changes in output (adjusted for I+G)

dLambda = diff(log(Lambda_hat),1); %log-changes in Lambda
dMRS = diff(log(MRS_hat),1); %log-changes in MRS
dMRT = diff(log(MRT_hat),1); %log-changes in MRT
dDelta = diff(log(Delta_hat),1); %log-changes in Delta
dEta = diff(Eta,1); %changes in Eta

%dQ_cor = corr(dQ); %correlation GDP-weighted exchange rates
Moments = NaN(N,27); 
for i = 1:N
    if Sample(i)==1 %require no missing observations 
        G = cov([dQ(:,i) dQusd(:,i) dPsi(:,i) dLambda(:,i) dMRS(:,i) dMRT(:,i) dDelta(:,i) dEta(:,i) log(Psi_hat(1:end-1,i)) log(Lambda_hat(1:end-1,i)) dYC(:,i,1)-dYC(:,i,2) dC(:,i,1)-dC(:,i,2)-(dYC(:,i,1)-dYC(:,i,2)) dC(:,i,1)-dC(:,i,2)],'omitrows');
        Moments(i,1) = G(1,2)/sqrt(G(1,1)*G(2,2)); %cor(Q1,Q2)
        Moments(i,2) = sqrt(G(2,2)/G(1,1)); %std(Q2)/std(Q1)
        Moments(i,3) = G(1,5)/sqrt(G(1,1)*G(5,5)); %cor(MRS,Q)
        Moments(i,4) = G(6,5)/sqrt(G(6,6)*G(5,5)); %cor(MRS,MRT)
        Moments(i,5) = G(1,6)/sqrt(G(6,6)*G(1,1)); %cor(Q,MRT)
        Moments(i,6) = sqrt(G(6,6)); %std(MRT)
        Moments(i,7) = sqrt(G(3,3)); %std(Psi)
        Moments(i,8) = sqrt(G(4,4)); %std(Lambda)
        Moments(i,9) = sqrt(G(1,1)); %std(Q)
        Moments(i,10) = sqrt(G(5,5)); %std(MRS)
        Moments(i,11) = G(7,8)/sqrt(G(7,7)*G(8,8)); %cor(Delta,Eta)
        Moments(i,12) = sqrt(G(7,7)); %std(Delta)
        Moments(i,13) = G(1,7)/sqrt(G(7,7)*G(1,1)); %cor(Q,Delta)
        Moments(i,14) = G(3,4)/sqrt(G(3,3)*G(4,4)); %cor(Psi,Lambda)
        Moments(i,15) = sqrt(G(1,1)/G(6,6)); %std(Q1)/std(Q2)
        Moments(i,16) = sqrt(G(9,9)); %std(Psi) in levels
        Moments(i,17) = sqrt(G(10,10)); %std(Lambda) in levels 
        Moments(i,18) = G(5,11)/sqrt(G(5,5)*G(11,11)); %cor(dC,dYC)
        Moments(i,19) = G(6,12)/sqrt(G(6,6)*G(12,12)); %cor(dMRT,dC-dYC)
        Moments(i,20) = sqrt(G(13,13)); %std(C/C*)

        G = log([Q_hat(:,i,2) Psi_hat(:,i) Lambda_hat(:,i) MRS_hat(:,i) MRT_hat(:,i) Delta_hat(:,i) C_hat(:,i,1)./C_hat(:,i,2)]); 
        Moments(i,21:27) = abs(G(end,:)-G(1,:)); 
    end
end

%% WELFARE
Delta_hat_c(:,:,1:2) = repmat(Delta_hat,1,1,2); %counterfactual path of delta: as in data

Lambda_hat_c = ones(T,N); %no lambda
Lambda_hat_c(:,:,2) = exp(flip(repmat((0:T-1)',1,N),1).*repmat(mean(-dLambda,1),T,1)); %counterfactual path of lambda: only trend 

WT0 = beta.^(1:T)'; %intertemporal weights in welfare
WT = repmat(WT0,1,N,2)./repmat(sum(repmat(WT0,1,N,2).*C_hat.^(1-sigma),1),T,1,1); 

Gap=NaN(N,2); %this will check we satisfy the W^* constraint with equality
L_end=NaN(N,2,2); %this will be used if the global method fails

Tau1 = ones(N,2,2); 
L = zeros(N,2); 
C_hat_c = NaN(T,N,2);
Cii_hat_c = NaN(T,4,N);
for ii = 1:2
    L_lim = [0.01*min(Lambda,[],1)' 10*max(Lambda,[],1)']; %minimum and maximum values for lambda
    for i = 1:N
        if Sample(i)==1
            eps = 1;
            while eps>0.1^8
                L(i,ii) = mean(L_lim(i,:)); %update lambda
                for t = 1:T
                    par = [tau(t,i,1)*tau(t,i,2)*Delta_hat_c(t,i,ii)/G_hat(t,i),L(i,ii)*Lambda_hat_c(t,i,ii),YC_hat(t,i,1),YC_hat(t,i,2),gamma(t,i,1),gamma(t,i,2),alpha_c(i,1),alpha_c(i,2),sigma,theta,tau(t,i,1),tau(t,i,2)]; %counterfactual shocks and parameters
                    CH = best_CH_trade(par); %solve for counterfactual C_H that maximizes Planner's objective

                    Cii_hat_c(t,1,i) = CH; %update consumption components: CH
                    Cii_hat_c(t,3,i) = (par(3)-(1-par(7))*Cii_hat_c(t,1,i))/par(7)/par(11); %CH*
                    Cii_hat_c(t,4,i) = (1/Cii_hat_c(t,3,i)+(1-par(8))/par(8)/par(12)*par(1)^theta/Cii_hat_c(t,1,i))^(-1)*par(1)^theta*par(4)/par(8)/par(12)/Cii_hat_c(t,1,i); %CF*
                    Cii_hat_c(t,2,i) = 1/par(8)/par(12)*(par(4)-(1-par(8))*Cii_hat_c(t,4,i)); %CF
  
                    C_hat_c(t,i,1) = ((1-par(5))*Cii_hat_c(t,1,i)^((theta-1)/theta)+par(5)*Cii_hat_c(t,2,i)^((theta-1)/theta))^(theta/(theta-1));
                    C_hat_c(t,i,2) = ((1-par(6))*Cii_hat_c(t,4,i)^((theta-1)/theta)+par(6)*Cii_hat_c(t,3,i)^((theta-1)/theta))^(theta/(theta-1));
                end
                Tau1(i,:,ii) = sum(WT(:,i,:).*C_hat_c(:,i,:).^(1-sigma),1).^(1/(1-sigma))-1; %welfare gains/losses in permanent consumption units
                if Tau1(i,2,ii)>0
                    L_lim(i,1) = (L(i,ii)+L_lim(i,1))/2; %update lambda min and max
                else
                    L_lim(i,2) = (L(i,ii)+L_lim(i,2))/2;
                end
                eps = (L_lim(i,2)-L_lim(i,1))/L_lim(i,2);
            end
            L_end(i,:,ii)=L_lim(i,:); %save brackets for lagrange multiplier (used if non-convex)
            Gap(i,ii)=Tau1(i,2,ii); %Foreign value constraint
        end
        i
    end
end
Tau1(Tau1==1) = NaN;
Tau1 = Tau1*100; %convert welfare changes in percent
Tau_SPP = reshape(Tau1(:,1,:),[],2); %home country welfare across two counterfactuals

nonconvex=abs(Gap)>1e-7; %there is a nonconvexity at the *optimum*.  these countries fail to deliver a true optimum using Lagrangian techniques
for ii = 1:2
    if any(nonconvex(:,ii))
        fprintf('Counterfactual %d: nonconvex at opt for %s\n', ii, strjoin(ID(nonconvex(:,ii)), ', '));            
    end
end

%for countries where the global Lagrangian method fails, solve the problem directly
%use CH (Cii_hat) from data and lambda brackets (L_end) as initial guesses
for ii = 1:2
    for i = find(nonconvex(:,ii))'
        [Tau_SPP(i,ii), gapD, ~,infoD] = counterfactual_local_trade(YC_hat(:,i,1), YC_hat(:,i,2), ...
            tau(:,i,1).*tau(:,i,2).*Delta_hat_c(:,i,ii)./G_hat(:,i),...
            Lambda_hat_c(:,i,ii), ...
            gamma(:,i,1), gamma(:,i,2), alpha_c(i,1), alpha_c(i,2), sigma, theta, WT(:,i,1), WT(:,i,2), Cii_hat(:,1,i), L_end(i,:,ii),tau(:,i,1),tau(:,i,2));
        if infoD.flag<=0 || abs(gapD)>1e-7
            fprintf('  warning: failed convergence for %s\n', ID{i});
        end
    end
end

%% WELFARE: PE
Psi_trend = ones(T,N);
Psi_trend(:,:,2) = exp(flip(repmat((0:T-1)',1,N),1).*repmat(mean(-dPsi,1),T,1)); %end points 

WF = zeros(N,2);
for i = 1:2
    Psi_trend1 = Psi_trend(:,:,i); 
    Psi_level = sum(repmat(WT0,1,N).*Psi_hat.*C_hat(:,:,1).^(1-sigma),1)./sum(repmat(WT0,1,N).*Psi_hat.^(1-1/sigma).*C_hat(:,:,1).^(1-sigma).*Psi_trend1.^(1/sigma),1); %counterfactual level of Psi^(1/sigma)
    WF1 = repmat(WT0,1,N).*C_hat(:,:,1).^(1-sigma); %welfare component 1
    WF1 = WF1./repmat(sum(WF1,1),T,1);
    WF1 = 100*(Psi_level.*sum(WF1.*(Psi_hat./Psi_trend1).^(1-1/sigma),1).^(1/(1-sigma))-1); %PE benefits from eliminating Psi (in % of permanent consumption units)
    WF(:,i) = WF1';
end



%% PRICES
g01 = repmat(gamma0(:,1)',T,1);
g02 = repmat(gamma0(:,2)',T,1);

gamma_H_root_hat = (1-gamma(:,:,1))./(1-g01);
gamma_F_root_hat = gamma(:,:,1)./g01;
gamma_Hstar_root_hat = gamma(:,:,2)./g02;
gamma_Fstar_root_hat = (1-gamma(:,:,2))./(1-g02);

CH_hat = reshape(Cii_hat(:,1,:),T,N);
CF_hat = reshape(Cii_hat(:,2,:),T,N);
CHstar_hat = reshape(Cii_hat(:,3,:),T,N);
CFstar_hat = reshape(Cii_hat(:,4,:),T,N);

P_FH_hat(:,:,1) = gamma_F_root_hat./gamma_H_root_hat.*(CH_hat./CF_hat).^(1/theta); %PF/PH
P_FH_hat(:,:,2) = gamma_Fstar_root_hat./gamma_Hstar_root_hat.*(CHstar_hat./CFstar_hat).^(1/theta); %PF*/PH*

P_home = (1-g01).*gamma_H_root_hat.^theta ...
    + g01.*gamma_F_root_hat.^theta.*P_FH_hat(:,:,1).^(1-theta);

P_foreign = (1-g02).*gamma_Fstar_root_hat.^theta.*P_FH_hat(:,:,2).^(1-theta) ...
    + g02.*gamma_Hstar_root_hat.^theta;

P_HH_hat = Q_hat(:,:,2).*(P_foreign./P_home).^(1/(theta-1)); %PH*/PH
P_FF_hat = P_FH_hat(:,:,1)./P_FH_hat(:,:,2)./P_HH_hat; %PF/PF*

M_hat(:,:,1) = P_FH_hat(:,:,1)./P_FH_hat(:,:,2)./P_HH_hat./tau(:,:,2); %LOP deviations: PF/(tauF*PF*)
M_hat(:,:,2) = P_HH_hat./tau(:,:,1); %LOP deviations: PH*/(tauH*PH)
W_hat = P_FH_hat(:,:,2).*P_HH_hat; %PPI-RER PF*/PH

MomentsP = NaN(5,3,N);
for i = 1:N
    if Sample(i)==1 %require no missing observations 
        G = diff(log([P_FH_hat(:,i,1) P_FH_hat(:,i,2) M_hat(:,i,2) 1./M_hat(:,i,1) Delta_hat(:,i)]));
        MomentsP(:,1,i) = std(G,0);
        for ii = 1:5
            MomentsP(ii,2,i) = corr(G(:,ii),diff(log(Q_hat(:,i,2))));
            MomentsP(ii,3,i) = corr(G(:,ii),diff(log(Psi_hat(:,i))));
        end
    end
end
MomentsP_table = mean(MomentsP,3,'omitnan'); 



%% EXPORT DATA
save('Variables_Trade'); %save all variables


toc