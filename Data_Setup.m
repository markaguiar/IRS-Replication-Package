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
ID(contains(ID,{'SDN';'BDI';'PSE'})==1) = []; %drop Sudan, Burundi, and West Bank
id_US = find(contains(ID,'USA')==1); %US number
N = length(ID); %number of countries (excluding RoW)
D = V_ob(:,ismember(ID1,ID)==1,:); %WDI series for subsample



%% VARIABLES
GDP = D(:,:,5); %nominal GDP (in USD) 
ABS = GDP.*(100-D(:,:,7)+D(:,:,6))/100; %nominal absorption (in USD)
CON = GDP.*D(:,:,9)/100; %nominal consumption (in USD) 
IM = GDP.*D(:,:,6)/100; %nominal imports (in USD)
EX = GDP.*D(:,:,7)/100; %nominal exports (in USD)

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
P = D(:,:,1); %population size

Y_hat = Y./repmat(Y(T0,:),T,1); %real output relative to base year
C_hat = C./repmat(C(T0,:),T,1); %real consumption relative to base year
A_hat = A./repmat(A(T0,:),T,1); %real absorption relative to base year
Q_hat = Q./repmat(Q(T0,:),T,1); %RER against usd relative to base year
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
alpha_c = alpha./(alpha+(1-alpha).*C0./A0.*flip(A0./C0,2)); %consumption export shares

wty = Y0(:,1)/sum(Y0(:,1)); %country weights by real output




%% ROW AGGREGATION
Y_world_hat = Y_hat(:,:,1)*wty; %world output/absorption index
C_world_hat = C_hat(:,:,1)*wty; %world consumption index
for i = 1:N
    Y_hat(:,i,2) = (Y_world_hat-wty(i)*Y_hat(:,i,1))/(1-wty(i)); %RoW output index
    A_hat(:,i,2) = (Y_world_hat-wty(i)*A_hat(:,i,1))/(1-wty(i)); %RoW absorption index
    C_hat(:,i,2) = (C_world_hat-wty(i)*C_hat(:,i,1))/(1-wty(i)); %RoW consumption index
    
    wty_ = wty([1:i-1 i+1:end])/sum(wty([1:i-1 i+1:end])); %weights excluding country i
    Q_hat(:,i,2) = Q_hat(:,i,1)./(Q_hat(:,[1:i-1 i+1:end],1)*wty_); %weighted RER index against RoW
    P_hat(:,i,2) = (sum(P,2)-P(:,i))./repmat(sum(P(T0,:))-P(T0,i),T,1); %RoW population relative to base year

end


