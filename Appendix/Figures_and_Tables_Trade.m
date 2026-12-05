
tic 
clear
close all
set(0,'defaultFigureVisible','on')
set(0,'defaultTextInterpreter','latex')
set(0,'defaultAxesTickLabelInterpreter','latex');  
set(0,'defaultLegendInterpreter','latex');


%% INPUTS
prefix   = 'AppendixFigures/'; %names of all figures

load('Variables_Trade'); %import saved variables
cset = {'USA','GBR','CHE','AUS','JPN','MEX','CHN','RUS','ZAF'}; %select countries for illustration
I = NaN(9,1);
for i = 1:9
    I(i) = find(contains(ID,cset(i))); 
end

%% Summary Statistics

% Long Differences
LD_MRT = log(MRT_hat(end,:) ./ MRT_hat(1,:));
LD_Q = log(Q_hat(end,:,2) ./ Q_hat(1,:,2));
LD_Lambda = log(Lambda_hat(end,:) ./ Lambda_hat(1,:));
LD_Delta = log(Delta_hat(end,:) ./ Delta_hat(1,:));
LD_Psi = log(Psi_hat(end,:) ./ Psi_hat(1,:));
LD_CCstar = 1/sigma*log(MRS_hat(end,:) ./ MRS_hat(1,:));
   
% Compute mean absolute values
mean_LD_MRT = mean(abs(LD_MRT));
mean_LD_Q = mean(abs(LD_Q));
mean_LD_Lambda = mean(abs(LD_Lambda));
mean_LD_Delta = mean(abs(LD_Delta));
mean_LD_Psi = mean(abs(LD_Psi));
mean_LD_CCstar = mean(abs(LD_CCstar));

% First Differences
FD_MRT = diff(log(MRT_hat));      
FD_Q = diff(log(Q_hat(:,:,2)));
FD_Lambda = diff(log(Lambda_hat));
FD_Delta = diff(log(Delta_hat));
FD_Psi = diff(log(Psi_hat));
FD_CCstar = diff(log(MRS_hat)/sigma);

% standard deviation across all time 
std_FD_MRT = std(FD_MRT,1,1); 
std_FD_Q = std(FD_Q,1,1);
std_FD_Lambda = std(FD_Lambda,1,1);
std_FD_Delta = std(FD_Delta,1,1);
std_FD_Psi = std(FD_Psi,1,1);
std_FD_CCstar = std(FD_CCstar,1,1);

%Correlation with Q
X=FD_CCstar;
Y=diff(log(Q_hat(:,:,2)));
rho_CCstar_Q = arrayfun(@(i) corr(X(:,i), Y(:,i)), 1:size(X,2));

%Correlation with Qtilde
Y=FD_MRT;
rho_CCstar_MRT = arrayfun(@(i) corr(X(:,i), Y(:,i)), 1:size(X,2));



% Create summary table
Variable = {'MRT'; 'Q'; 'Lambda'; 'Delta'; 'Psi'; 'C/Cstar'};
MeanAbs_LD = [mean_LD_MRT; mean_LD_Q; mean_LD_Lambda; mean_LD_Delta; mean_LD_Psi; mean_LD_CCstar];
FD_mat = [std_FD_MRT(:), std_FD_Q(:), std_FD_Lambda(:), std_FD_Delta(:), std_FD_Psi(:), std_FD_CCstar(:)];
Std_means = mean(FD_mat)';  % mean of each column


SummaryTable = table(Variable, MeanAbs_LD, Std_means);


% Display Table A1
disp(SummaryTable);


%% Global trade shares

valid = Sample==1;

% Model quantity levels relative to the 2019 calibration
A_level = A_hat(:,valid,1).*A0(valid,1)';
Y_level = Y_hat(:,valid,1).*Y0(valid,1)';


% Global imports to absorption
GAMMA_global = sum(IM(:,valid),2)./sum(ABS(:,valid),2); %data
Gamma_global = sum(Gamma(:,valid,1).*A_level,2)./sum(A_level,2); %model


% Global exports to PPP-adjusted GDP
ALPHA_global = sum(EX(:,valid),2)./sum(YY(:,valid,1),2); %data
Alpha_global = sum(Alpha(:,valid,1).*Y_level,2)./sum(Y_level,2); %model

% Figure A1 (a)
figure
h1 = plot(time,100*GAMMA_global,'Color','#0072BD','LineWidth',1.5);
hold on
h2 = plot(time,100*Gamma_global,'--','Color','#0072BD','LineWidth',1.5);
h3 = plot(time,100*ALPHA_global,'Color','#D95319','LineWidth',1.5);
h4 = plot(time,100*Alpha_global,'--','Color','#D95319','LineWidth',1.5);

xlim([time(1) time(end)])
xlabel('Year','Interpreter','Latex','FontSize',18)
ylabel('Percent','Interpreter','Latex','FontSize',18)
set(gca,'FontSize',17)
box off
legend([h1;h2;h3;h4], ...
    {'IM share: data','IM share: model','EX share: data','EX share: model'}, ...
    'Interpreter','Latex','Location','Northwest','FontSize',15);
legend('boxoff')
exportgraphics(gcf,fullfile([prefix 'Global_trade_shares.pdf']));


%% Cross-country fit of trade-share growth

% Ratios between the final and initial years
dIM_data = (GAMMA(end,:,1)./GAMMA(1,:,1))'; %imports/absorption: data
dIM_model = (Gamma(end,:,1)./Gamma(1,:,1))'; %imports/absorption: model
dEX_data = (ALPHA(end,:,1)./ALPHA(1,:,1))';  %exports/GDP: data
dEX_model = (Alpha(end,:,1)./Alpha(1,:,1))'; %exports/GDP: model

% Imports to absorption
valid_IM = Sample==1 & isfinite(dIM_data) & isfinite(dIM_model);

x = dIM_data(valid_IM);
y = dIM_model(valid_IM);
lims = [0.5 2];

%Figure A1 (b)
figure
scatter(x,y,2000*max(wty(valid_IM),0.01),'filled')
hold on
plot(lims,lims,'k','LineWidth',1)
xlim(lims)
ylim(lims)
axis square
xlabel('$(IM/A)_T/(IM/A)_1$: data','Interpreter','Latex','FontSize',20)
ylabel('$(IM/A)_T/(IM/A)_1$: model','Interpreter','Latex','FontSize',20)
set(gca,'FontSize',20)
exportgraphics(gcf,fullfile([prefix 'Imports_scatter.pdf']));


% Exports to GDP
valid_EX = Sample==1 & isfinite(dEX_data) & isfinite(dEX_model);

x = dEX_data(valid_EX);
y = dEX_model(valid_EX);
lims = [0.5 3];

%Figure A1 (c)
figure
scatter(x,y,2000*max(wty(valid_EX),0.01),'filled')
hold on
plot(lims,lims,'k','LineWidth',1)
xlim(lims)
ylim(lims)
axis square
xlabel('$(EX/Y)_T/(EX/Y)_1$: data','Interpreter','Latex','FontSize',20)
ylabel('$(EX/Y)_T/(EX/Y)_1$: model','Interpreter','Latex','FontSize',20)
set(gca,'FontSize',20)
exportgraphics(gcf,fullfile([prefix 'Exports_scatter.pdf']));

%% Histogram

%Figure A2 (a)
figure 
h1 = histogram(Moments(:,3), 'Binedges',[-1 -0.75 -0.5 -0.25 0 0.25 0.5 0.75 1],'FaceColor', '#0072BD', 'FaceAlpha', 0.6,'Normalization','probability');
hold on;
h2 = histogram(Moments(:,4), 'Binedges',[-1 -0.75 -0.5 -0.25 0 0.25 0.5 0.75 1],'FaceColor', '#D95319', 'FaceAlpha', .6,'Normalization','probability');

legend('corr$\left(\Delta \log\left(C/C^\ast\right),\Delta \log \mathcal{Q} \right)$','corr$(\Delta \log\left(C/C^\ast\right),\Delta \log \tilde\mathcal{Q} )$','Location','Northwest','FontSize',15,'Interpreter','Latex')
legend('boxoff')
yl = ylim; 
ylim([yl(1) 1.05*yl(2)]);
set(gca,'YTick',[],'FontSize',20)
exportgraphics(gcf, fullfile([prefix 'histogram.pdf']));


%% Correlation Scatter 

%Figure A2 (b)
figure 
scatter(rho_CCstar_Q,rho_CCstar_MRT,2000*max(wty(1:N),0.01),'filled')
hold on
line([-1 1],[-1 1],'Color','k')
xlim([-1 1])
ylim([-1 1])
xlabel('corr$\left(\Delta \log\left(C/C^\ast\right),\Delta \log \mathcal{Q}\right)$','FontSize',20,'Interpreter','Latex')
ylabel('corr$(\Delta \log\left(C/C^\ast\right),\Delta \log \tilde\mathcal{Q})$','FontSize',20,'Interpreter','Latex')
set(gca,'FontSize',20)
exportgraphics(gcf, fullfile([prefix 'corr_scatter.pdf']));


%% Welfare
%Zero lambda
x = Tau_SPP(:,1);
SummaryTable = table( ...
    mean(x), ...
    prctile(x,10), ...
    median(x), ...
    prctile(x,90), ...
    'VariableNames', {'Mean','P10','Median','P90'} ...
);
SummaryTable = varfun(@(v) round(v,2), SummaryTable);
%Table A2 Column 1 Top Panel
disp("Zero lambda")
disp(SummaryTable)

%Lambda -- linear trend
x = Tau_SPP(:,2);
SummaryTable = table( ...
    mean(x), ...
    prctile(x,10), ...
    median(x), ...
    prctile(x,90), ...
    'VariableNames', {'Mean','P10','Median','P90'} ...
);
SummaryTable = varfun(@(v) round(v,2), SummaryTable);
%Table A2 Column 2 Top Panel
disp("Linear Trend lambda")
disp(SummaryTable)

%Zero psi
x = WF(:,1);
SummaryTable = table( ...
    mean(x), ...
    prctile(x,10), ...
    median(x), ...
    prctile(x,90), ...
    'VariableNames', {'Mean','P10','Median','P90'} ...
);
SummaryTable = varfun(@(v) round(v,2), SummaryTable);
%Table A2 Column 1 Bottom Panel
disp("Zero Psi")
disp(SummaryTable)

%Psi -- linear trend
x = WF(:,2);
SummaryTable = table( ...
    mean(x), ...
    prctile(x,10), ...
    median(x), ...
    prctile(x,90), ...
    'VariableNames', {'Mean','P10','Median','P90'} ...
);
SummaryTable = varfun(@(v) round(v,2), SummaryTable);
%Table A2 Column 2 Bottom Panel
disp("Linear Trend Psi")
disp(SummaryTable)

%% DECENTRALIZED PRICES
% Figure A3
figure
for ii = 1:9
    i = I(ii);
    subplot(3,3,ii)
    h1 = plot(time,M_hat(:,i,2),'LineWidth',1.5); %PH*/(tau*PH)
    hold on
    h2 = plot(time,P_FH_hat(:,i,1),'LineWidth',1.5); %PF/PH
    h3 = plot(time,P_FH_hat(:,i,2),'LineWidth',1.5); %PF*/PH*
    h4 = plot(time,Q_hat(:,i,2),'k:','LineWidth',1.5);
    title(ID(i))
    set(gca,'FontSize',15)
end

h = [h1;h2;h3;h4];
lg = legend(h,{'$\mathcal{E}P_H^*/\tau P_H$','$P_F/P_H$','$P_F^*/P_H^*$','$\mathcal{Q}$'}, ...
    'Interpreter','Latex','Orientation','Horizontal','Location','Southoutside','FontSize',17);
legend('boxoff')
pos = lg.Position;
lg.Position = [0.2 0 0.6 pos(4)];
exportgraphics(gcf,fullfile([prefix 'P_FH_HH_countries.pdf']))


