tic
clear
%set(groot,'defaultAxesTickLabelInterpreter','latex');  



%% INPUTS
WDI = readtable('wb_data_1962_2022.csv'); %WDI data

T1 = 1962; %initial period
T2 = 2022; %end period
TT = (2000:2019)'; %choose subperiod

Year0 = 2019; %base period

beta = 0.96; %discount factor
sigma = 2; %inverse of inter-temporal elasticity
theta = 4; %intra-temporal elasticity



%% SAMPLE
Year = (T1:T2)'; %years
T = length(Year); %sample length

ID1 = unique(WDI.country,'stable'); %WDI country codes
N1 = length(ID1); %number of countries
varm = {'pop';'DEC_er';'inf_cpi';'inf_defl';'n_Y';'M_in_Y';'X_in_Y';'r_C';'C_in_Y';'ppp_cf_to_er'}; %WDI variables: 1) population, 2) ER (against USD), 3) CPI inflation, 4) deflator inflation, 5) GDP in current USD, 6-7) imports/exports as % of GDP, 8) real C, 9) C as % of GDP, 10) PPP conversion factor
n_var = length(varm); %number of variables
V = NaN(T,N1,n_var);
for i = 1:n_var
    var_name = varm{i}; 
    field = WDI.(var_name);
    V(:,:,i) = reshape(field,T,N1); %add corresponding variables
end

per20 = TT-T1+1;
T = length(TT); %number of periods in subsample
T0 = Year0-min(TT)+1; %base year in new sample
time = Year(per20); %years

V_ob = V(per20,:,:); %subperiod
ob_macro = max(max(isnan(V_ob),[],3),[],1); %countries with missing macro data over this period
ID = ID1(ob_macro==0); %keep only balanced sample
ID(contains(ID,{'HKG';'LUX';'SGP';'BHR';'IRL';'MYS'})==1) = []; %drop countries with high exports/imports to GDP
ID(contains(ID,{'SDN';'BDI'})==1) = []; %drop Sudan, Burundi
id_US = find(contains(ID,'USA')==1); %US number
N = length(ID); %number of countries (excluding RoW)
D = V_ob(:,ismember(ID1,ID)==1,:); %WDI series for subsample



%% VARIABLES
GDP = D(:,:,5); %nominal GDP (in USD) 
ABS = GDP.*(100-D(:,:,7)+D(:,:,6))/100; %nominal absorption (in USD)
CON = GDP.*D(:,:,9)/100; %nominal consumption (in USD) 
IM = GDP.*D(:,:,6)/100; %nominal imports (in USD)
EX = GDP.*D(:,:,7)/100; %nominal exports (in USD)

% id_world = find(contains(WDI.country,'WLD')==1); %world aggregates
% GDP_world = WDI.n_Y(id_world(per20)); %global GDP
% GDP_row = GDP_world-sum(GDP,2); %GDP RoW

CPI = ones(T,N); %CPI relative to base year
DEF = ones(T,N); %deflation relative to base year
for t = T0+1:T
    CPI(t,:) = CPI(t-1,:).*(1+D(t,:,3)/100); 
    DEF(t,:) = DEF(t-1,:).*(1+D(t,:,4)/100); 
end
for t = 1:T0-1
    CPI(T0-t,:) = CPI(T0-t+1,:)./(1+D(T0-t+1,:,3)/100); 
    DEF(T0-t,:) = DEF(T0-t+1,:)./(1+D(T0-t+1,:,4)/100); 
end

Y = GDP.*D(:,:,2)./DEF; %real GDP
A = ABS.*D(:,:,2)./DEF; %real absorption (=C+I+G)
C = D(:,:,8)./repmat(CPI(Year(per20)==2015,:),T,1); %real consumption in base-year (2019) units
Q = D(:,:,2).*repmat(CPI(:,id_US),1,N)./CPI; %RER against the dollar
%E = D(:,:,2); %NER against the dollar
P = D(:,:,1); %population size

Y_hat = Y./repmat(Y(T0,:),T,1); %real output relative to base year
C_hat = C./repmat(C(T0,:),T,1); %real consumption relative to base year
A_hat = A./repmat(A(T0,:),T,1); %real absorption relative to base year
Q_hat = Q./repmat(Q(T0,:),T,1); %RER against usd relative to base year
%E_hat = E./repmat(E(T0,:),T,1); %NER against usd relative to base year
P_hat = P./repmat(P(T0,:),T,1); %population relative to base year


%% BASE YEAR VALUES 
YY = GDP./D(:,:,10); %PPP-adjusted GDP
Ypc = YY(T0,:,1)./P(T0,:)/1000; %PPP-adjusted GDP per capita (thousands of current international dollars)
AA = ABS; %real absorption
CC = CON; %real consumption
GAMMA = IM./ABS; %import shares
ALPHA = zeros(T,N,2);
for i = 1:N
    GAMMA(:,i,2) = EX(:,i)./(sum(ABS,2)-ABS(:,i)); %import share for RoW  
    YY(:,i,2) = sum(YY(:,:,1),2)-YY(:,i,1); %PPP-adjusted GDP of RoW
    AA(:,i,2) = sum(AA(:,:,1),2)-AA(:,i,1); %real absorption
    CC(:,i,2) = sum(CC(:,:,1),2)-CC(:,i,1); %real consumption

    ALPHA(:,i,1) = EX(:,i)./YY(:,i,1); %export shares
    ALPHA(:,i,2) = IM(:,i)./YY(:,i,2); 
end 
Y0 = reshape(YY(T0,:,:),N,2); %base-year real output
A0 = reshape(AA(T0,:,:),N,2); %base-year real absorption 
C0 = reshape(CC(T0,:,:),N,2); %base-year real consumption

gamma = reshape(GAMMA(T0,:,:),N,2); %import shares
alpha = reshape(ALPHA(T0,:,:),N,2); %export shares
%singularity = (1-alpha(:,1)).*(1-alpha(:,2)).*gamma(:,1).*gamma(:,2)./(alpha(:,1).*alpha(:,2).*(1-gamma(:,1)).*(1-gamma(:,2))); %check identification
alpha_c = alpha./(alpha+(1-alpha).*C0./A0.*flip(A0./C0,2)); %consumption export shares

wty = Y0(:,1)/sum(Y0(:,1)); %country weights by real output
%wta = wty;
%wtc = wty;




%% ROW AGGREGATION
Y_world_hat = Y_hat(:,:,1)*wty; %world output/absorption index
%A_world_hat = A_hat(:,:,1)*wty; %world absorption index
C_world_hat = C_hat(:,:,1)*wty; %world consumption index
for i = 1:N
    Y_hat(:,i,2) = (Y_world_hat-wty(i)*Y_hat(:,i,1))/(1-wty(i)); %RoW output index
    A_hat(:,i,2) = (Y_world_hat-wty(i)*A_hat(:,i,1))/(1-wty(i)); %RoW absorption index
    C_hat(:,i,2) = (C_world_hat-wty(i)*C_hat(:,i,1))/(1-wty(i)); %RoW consumption index
    
    wty_ = wty([1:i-1 i+1:end])/sum(wty([1:i-1 i+1:end])); %weights excluding country i
    Q_hat(:,i,2) = Q_hat(:,i,1)./(Q_hat(:,[1:i-1 i+1:end],1)*wty_); %weighted RER index against RoW
    %E_hat(:,i,2) = E_hat(:,i,1)./(E_hat(:,[1:i-1 i+1:end],1)*wty_); %weighted NER index against RoW
    P_hat(:,i,2) = (sum(P,2)-P(:,i))./repmat(sum(P(T0,:))-P(T0,i),T,1); %RoW population relative to base year

end



%% ALLOCATION
H = 2000;
kk = 10; 
EPS = NaN(T,N,H);
for i = 1:N
    for t = 1:T
        for ii = 1:H
            AHH = kk*ii/H;
            AHF = (Y_hat(t,i,1)-(1-alpha(i,1))*AHH)/alpha(i,1);
            AFH = ((A_hat(t,i,1)^((theta-1)/theta)-(1-gamma(i,1))*AHH^((theta-1)/theta))/gamma(i,1))^(theta/(theta-1));
            AFF = (Y_hat(t,i,2)-alpha(i,2)*AFH)/(1-alpha(i,2));
            EPS(t,i,ii) = log(A_hat(t,i,2)^((theta-1)/theta)/((1-gamma(i,2))*AFF^((theta-1)/theta)+gamma(i,2)*AHF^((theta-1)/theta)));
        end
    end
end
EPS(imag(EPS)~=0) = NaN;
EPS_ind = sum((EPS>0),3).*sum((EPS<0),3)>0;
%sol = sum(EPS_ind,'all')/T/N;

Sample = ones(N,1); %select countries
Sample(sum(EPS_ind,1)<T) = 0; %exclude countries w/ no solution in some periods
%sum(Sample) %# of countries in sample
%sum(Sample.*wty) %share of total GDP in sample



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
w = 0.5;
options = optimoptions('fsolve','display','none','FunctionTolerance',0.1^15,'OptimalityTolerance',0.1^15,'StepTolerance',0.1^15);
J = [T0+1:T T0-1:-1:1];
for j = 1:T-1
    t = J(j); %period
    for i = 1:N
        if EPS_ind(t,i) == 1
            Aii_hat(t,1,i) = fsolve(@(x) log(A_hat(t,i,2)^((theta-1)/theta)/(((1-gamma(i,2))*((Y_hat(t,i,2)-alpha(i,2)*(((A_hat(t,i,1)^((theta-1)/theta)-(1-gamma(i,1))*x^((theta-1)/theta))/gamma(i,1))^(theta/(theta-1))))/(1-alpha(i,2)))^((theta-1)/theta)+gamma(i,2)*((Y_hat(t,i,1)-(1-alpha(i,1))*x)/alpha(i,1))^((theta-1)/theta)))),AHH_guess(t,i),options); %solve for AHH, AFH, AHF, AFF
            Aii_hat(t,2,i) = ((A_hat(t,i,1)^((theta-1)/theta)-(1-gamma(i,1))*Aii_hat(t,1,i)^((theta-1)/theta))/gamma(i,1))^(theta/(theta-1));
            Aii_hat(t,3,i) = (Y_hat(t,i,1)-(1-alpha(i,1))*Aii_hat(t,1,i))/alpha(i,1);
            Aii_hat(t,4,i) = (Y_hat(t,i,2)-alpha(i,2)*Aii_hat(t,2,i))/(1-alpha(i,2));
        end
    end
end
Aii_hat = (abs(imag(Aii_hat))<0.1^5).*real(Aii_hat)+(abs(imag(Aii_hat))>0.1^5).*Aii_hat; %get rid of tiny imaginary values
Aii_hat(repmat(reshape(EPS_ind,T,1,N),1,4,1)==0) = NaN;

AtoC(:,1:2,:) = repmat(reshape(C_hat(:,:,1)./A_hat(:,:,1),T,1,N),1,2,1); %convertion ratios 
AtoC(:,3:4,:) = repmat(reshape(C_hat(:,:,2)./A_hat(:,:,2),T,1,N),1,2,1);
Cii_hat = Aii_hat.*AtoC; %[CH CF CH* CF*]

delta = gamma(:,1).*gamma(:,2)./(1-gamma(:,1))./(1-gamma(:,2)).*(1-alpha_c(:,1)).*(1-alpha_c(:,2))./alpha_c(:,1)./alpha_c(:,2); %base-year delta
YC_hat(:,:,1) = (1-repmat(alpha_c(:,1)',T,1)).*reshape(Cii_hat(:,1,:),T,N)+repmat(alpha_c(:,1)',T,1).*reshape(Cii_hat(:,3,:),T,N); %keep output unchanged (corrected for I+G)
YC_hat(:,:,2) = (1-repmat(alpha_c(:,2)',T,1)).*reshape(Cii_hat(:,4,:),T,N)+repmat(alpha_c(:,2)',T,1).*reshape(Cii_hat(:,2,:),T,N);




%% LAGRANGE MULTIPLIERS AND WEDGES
Delta_hat = reshape((Cii_hat(:,1,:).*Cii_hat(:,4,:)./Cii_hat(:,2,:)./Cii_hat(:,3,:)).^(1/theta),T,N); %delta wedge (relative to base year)
LM = NaN(T,N,4); 
MRT = NaN(T,N); 
for t = 1:T
    for i = 1:N
        M1 = [-(1-gamma(i,1))*C_hat(t,i,1)^(1/theta-sigma)*Cii_hat(t,1,i)^((theta-1)/theta) (1-alpha_c(i,1))*Cii_hat(t,1,i) 0 -1;
            -gamma(i,1)*C_hat(t,i,1)^(1/theta-sigma)*Cii_hat(t,2,i)^((theta-1)/theta) 0 alpha_c(i,2)*Cii_hat(t,2,i) 1;
            0 alpha_c(i,1)*Cii_hat(t,3,i) 0 1;
            0 0 (1-alpha_c(i,2))*Cii_hat(t,4,i) -1]; %M1*(lambda nu nu* eta)=M2
        M2 = [0; 0; gamma(i,2)*C_hat(t,i,2)^(1/theta-sigma)*Cii_hat(t,3,i)^((theta-1)/theta); (1-gamma(i,2))*C_hat(t,i,2)^(1/theta-sigma)*Cii_hat(t,4,i)^((theta-1)/theta)]; %M1*(lambda nu nu* eta)=M2
        LM(t,i,:) = M1\M2;
        MRT(t,i) = (alpha_c(i,1)*Cii_hat(t,3,i)/C_hat(t,i,2)*LM(t,i,2)+(1-alpha_c(i,2))*Cii_hat(t,4,i)/C_hat(t,i,2)*LM(t,i,3))/((1-alpha_c(i,1))*Cii_hat(t,1,i)/C_hat(t,i,1)*LM(t,i,2)+alpha_c(i,2)*Cii_hat(t,2,i)/C_hat(t,i,1)*LM(t,i,3)); %planner's MRT (RER)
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
    if Sample(i)==1 %require at least 10 non-missing observations per country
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

% Moments_ = [Moments; mean(Moments,1,'omitnan'); median(Moments,1,'omitnan')]; 
% names = {'cor(Q1,Q2)','std(Q1)/std(Q2)','cor(MRS,Q)','cor(MRS,MRT)','cor(Q,MRT)','std(MRT)','std(Psi)','std(Lambda)','std(Q)','std(MRS)','cor(Delta,Eta)','std(Delta)','cor(Q,Delta)','cor(Psi,Lambda)','std(Q)/std(MRT)','std(Psi_hat)','std(Lambda_hat)','cor(C,YC)','cor(MRT,C-YC)','std(C/C*)','abs(Q)','abs(Psi)','abs(Lambda)','abs(MRS)','abs(MRT)','abs(Delta)','abs(C/C*)'};
% ID_ = ID;
% ID_(N+1:N+2) = {'mean';'median'}; 
% Moments_table = table(Moments_(:,1),'RowNames',ID_,'VariableNames',names(1)); %table with moments
% for j = 2:size(Moments,2)
%     Moments_table = addvars(Moments_table,Moments_(:,j),'NewVariableNames',names(j)); 
% end
% 
% Trends = reshape(mean([dLambda dC(:,:,1)-dC(:,:,2) dYC(:,:,1)-dYC(:,:,2) dQ],1,"omitnan"),N,[]); %trends
% Trends_cor = corr(Trends); %cross-country correlations in trends
% Trends_cor_table = table(Trends_cor(:,1),Trends_cor(:,2),Trends_cor(:,3),Trends_cor(:,4),'RowNames',{'dL','dC','dYC','dQ'},'VariableNames',{'dL','dC','dYC','dQ'}); %convert into table


%% WELFARE
Delta_hat_c(:,:,1:2) = repmat(Delta_hat,1,1,2); %counterfactual path of delta: as in data
%Delta_hat_c(:,:,3) = 1; %only SS values

Lambda_hat_c = ones(T,N); %no lambda
Lambda_hat_c(:,:,2) = exp(flip(repmat((0:T-1)',1,N),1).*repmat(mean(-dLambda,1),T,1)); %counterfactual path of lambda: only trend 
%Lambda_hat_c(:,:,3) = Lambda_hat; %lambda as in data

WT0 = beta.^(1:T)'; %intertemporal weights in welfare
WT = repmat(WT0,1,N,2)./repmat(sum(repmat(WT0,1,N,2).*C_hat.^(1-sigma),1),T,1,1); 

Gap=NaN(N,2); %this will check we satisfy the W^* constraint with equality
L_end=NaN(N,2,2); %this will be used if the global method fails

Tau1 = ones(N,2,3); 
L = zeros(N,3); 
C_hat_c = NaN(T,N,2);
Cii_hat_c = NaN(T,4,N);
for ii = 1:2%3
    L_lim = [0.01*min(Lambda,[],1)' 10*max(Lambda,[],1)']; %minimum and maximum values for lambda
    for i = 1:N
        if Sample(i)==1
            eps = 1;
            while eps>0.1^8
                L(i,ii) = mean(L_lim(i,:)); %update lambda
                for t = 1:T
                    par = [Delta_hat_c(t,i,ii),L(i,ii)*Lambda_hat_c(t,i,ii),YC_hat(t,i,1),YC_hat(t,i,2),gamma(i,1),gamma(i,2),alpha_c(i,1),alpha_c(i,2),sigma,theta]; %counterfactual shocks and parameters
                    %to_pl = @(x) FOC(x,par); %define function
                    %CH = fsolve(to_pl,Cii_hat(t,1,i),options); %solve for counterfactual C_H (relative to base-year equilibrium)
                    CH = best_CH(par); %solve for counterfactual C_H that maximizes Planner's objective
                    Cii_hat_c(t,1,i) = CH; %update consumption components: CH
                    Cii_hat_c(t,3,i) = (par(3)-(1-par(7))*Cii_hat_c(t,1,i))/par(7); %CH*
                    Cii_hat_c(t,4,i) = (1/Cii_hat_c(t,3,i)+(1-par(8))/par(8)*par(1)^theta/Cii_hat_c(t,1,i))^(-1)*par(1)^theta*par(4)/par(8)/Cii_hat_c(t,1,i); %CF*
                    Cii_hat_c(t,2,i) = 1/par(8)*(par(4)-(1-par(8))*Cii_hat_c(t,4,i)); %CF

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
%L(Tau1(:,1)==1) = NaN;
Tau_SPP = reshape(Tau1(:,1,:),[],3); %home country welfare across two counterfactuals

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
        [Tau_SPP(i,ii), gapD, ~,infoD] = counterfactual_local(YC_hat(:,i,1), YC_hat(:,i,2), Delta_hat_c(:,i,ii), Lambda_hat_c(:,i,ii), ...
            gamma(i,1), gamma(i,2), alpha_c(i,1), alpha_c(i,2), sigma, theta, WT(:,i,1), WT(:,i,2), Cii_hat(:,1,i), L_end(i,:,ii));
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
P_FH_hat(:,:,1) = ((reshape(Cii_hat(:,1,:),T,N)./C_hat(:,:,1)).^((1-theta)/theta)./repmat(gamma(:,1)',T,1)-(1./repmat(gamma(:,1)',T,1)-1)).^(1/(1-theta)); %PF/PH
P_FH_hat(:,:,2) = ((reshape(Cii_hat(:,4,:),T,N)./C_hat(:,:,2)).^((1-theta)/theta)./repmat(gamma(:,2)',T,1)-(1./repmat(gamma(:,2)',T,1)-1)).^(1/(theta-1)); %PF*/PH*
P_HH_hat = Q_hat(:,:,2).*(((1-repmat(gamma(:,2)',T,1)).*P_FH_hat(:,:,2).^(1-theta)+repmat(gamma(:,2)',T,1))./(1-repmat(gamma(:,1)',T,1)+repmat(gamma(:,1)',T,1).*P_FH_hat(:,:,1).^(1-theta))).^(1/(theta-1)); %PH*/PH


% M_hat(:,:,1) = P_FH_hat(:,:,1)./P_FH_hat(:,:,2)./P_HH_hat; %LOP deviations: PF/PF*
% M_hat(:,:,2) = P_HH_hat; %LOP deviations: PH*/PH
% W_hat = P_FH_hat(:,:,2).*P_HH_hat; %PPI-RER PF*/PH

% MomentsP = zeros(5,3,N); 
% for i = 1:N
%     if Sample(i)==1 %require at least 10 non-missing observations per country
%         G = diff(log([P_FH_hat(:,i,1) P_FH_hat(:,i,2) P_HH_hat(:,i) 1./M_hat(:,i,1) P_FH_hat(:,i,1)./P_FH_hat(:,i,2)]));
%         MomentsP(:,1,i) = std(G,1);
%         for ii = 1:5
%             MomentsP(ii,2,i) = corr(G(:,ii),diff(log(Q_hat(:,i,2))));
%             MomentsP(ii,3,i) = corr(G(:,ii),diff(log(Psi_hat(:,i))));
%         end
%     end
% end
% MomentsP_table = mean(MomentsP,3,'omitnan'); 
% 


% %% COUNTERFACTUAL EQUILIBRIUM
% 
% Psi_hat_c(:,:,1:2) = repmat(Psi_hat,1,1,2); %counterfactual psi shocks
% Psi_hat_c(:,:,3:4) = ones(T,N,2); 
% 
% M_hat_c(:,:,:,[1 3]) = repmat(M_hat,1,1,1,2); %counterfactual LOP deviations
% M_hat_c(:,:,1,[2 4]) = ones(T,N,1,2); %normalize PF/PF* to constant
% M_hat_c(:,:,2,[2 4]) = ones(T,N,1,2); %set PH*/PH to constant
% 
% Tau2 = NaN(N,2,4); %welfare change in permanent consumption units
% psi = NaN(N,4); %average psi
% for j = 1:4
%     W_hat_c = W_hat; %initial guess for counterfactual PPI-RER
%     CCQ_hat_c = NaN(T,N,3); %counterfactual values for C,C*,Q
%     Psi_lim = [0.1*ones(N,1) 10*ones(N,1)]; %minimum and maximum values for psi
%     Psi_lim(Sample==0,:) = NaN;
%     for i = 1:N
%         if Sample(i)==1
%             eps = 1;
%             while eps>0.1^8
%                 psi(i,j) = mean(Psi_lim(i,:)); %update average psi
%                 for t = 1:T
%                     par = [M_hat_c(t,i,1,j),M_hat_c(t,i,2,j),psi(i,j)*Psi_hat_c(t,i,j),YC_hat(t,i,1),YC_hat(t,i,2),gamma(i,1),gamma(i,2),alpha_c(i,1),alpha_c(i,2),sigma,theta]; %counterfactual shocks and parameters
%                     to_pl = @(x) EQM(x,par); %define function
%                     W_hat_c(t,i) = fsolve(to_pl,W_hat_c(t,i),options); %solve for counterfactual PPI-RER (relative to base-year equilibrium)
% 
%                     MC(1,1) = (1-par(8))*(1-par(6)+par(6)*(par(1)*W_hat_c(t,i))^(1-theta))^(theta/(1-theta)); %MC*(C C*)=(Y Y*)
%                     MC(1,2) = par(8)*((1-par(7))*par(2)^(theta-1)*W_hat_c(t,i)^(1-theta)+par(7))^(theta/(1-theta));
%                     MC(2,1) = par(9)*((1-par(6))*(par(1)*W_hat_c(t,i))^(theta-1)+par(6))^(theta/(1-theta));
%                     MC(2,2) = (1-par(9))*(1-par(7)+par(7)*par(2)^(1-theta)*W_hat_c(t,i)^(theta-1))^(theta/(1-theta));
% 
%                     cc = MC\par(4:5)'; %solve for C,C*
%                     CCQ_hat_c(t,i,1) = cc(1);
%                     CCQ_hat_c(t,i,2) = cc(2);
%                     CCQ_hat_c(t,i,3) = (cc(1)/cc(2))^sigma/par(3); %solve for Q
%                 end
%                 Tau2(i,:,j) = sum(WT(:,i,:).*CCQ_hat_c(:,i,1:2).^(1-sigma),1).^(1/(1-sigma))-1; %welfare gains/losses in permanent consumption units
%                 if Tau2(i,2,j)>0
%                     Psi_lim(i,1) = (psi(i,j)+Psi_lim(i,1))/2; %update psi min and max
%                 else
%                     Psi_lim(i,2) = (psi(i,j)+Psi_lim(i,2))/2;
%                 end
%                 eps = (Psi_lim(i,2)-Psi_lim(i,1))/Psi_lim(i,2);
%             end
%         end
%         i
%     end
% end
% Tau2(Tau2==1) = NaN; 
% Tau2 = Tau2*100; %convert welfare changes in percent
% Tau_EQM = reshape(Tau2(:,1,:),N,4); %welfare for Home
% 


%% EXPORT DATA
save('Variables'); %save all variables

toc