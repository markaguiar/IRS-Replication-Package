 
clear
close all
set(0,'defaultFigureVisible','off')
set(0,'defaultTextInterpreter','latex')
set(0,'defaultAxesTickLabelInterpreter','latex');  
set(0,'defaultLegendInterpreter','latex');
%set figure size
set(groot,'defaultFigureUnits','points','defaultFigurePosition',[100 100 640 410]);

%% INPUTS
 prefix   = './Figures/'; %names of all figures

load('Variables'); %import saved variables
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
%LD_MRS = log(MRS_hat(end,:) ./ MRS_hat(1,:));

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
X1=FD_CCstar;
X2=FD_Q;
rho_CCstar_Q = arrayfun(@(i) corr(X1(:,i), X2(:,i)), 1:size(X1,2));

%Correlation with Qtilde
X2=FD_MRT;
rho_CCstar_MRT = arrayfun(@(i) corr(X1(:,i), X2(:,i)), 1:size(X1,2));



% Create summary table
Variable = { 'C/Cstar'; 'Q'; 'MRT'; 'Psi'; 'Lambda'; 'Delta'};
    %'MRT'; 'Q'; 'Lambda'; 'Delta'; 'Psi';};
MeanAbs_LD = [mean_LD_CCstar; mean_LD_Q; mean_LD_MRT; mean_LD_Psi; mean_LD_Lambda; mean_LD_Delta];
FD_mat = [std_FD_CCstar(:), std_FD_Q(:), std_FD_MRT(:), std_FD_Psi(:), std_FD_Lambda(:), std_FD_Delta(:)];
Std_means = mean(FD_mat)';  % mean of each column


SummaryTable = table(Variable, MeanAbs_LD, Std_means);


% Display Table 1
disp(SummaryTable);


%% Baseline delta

%mean and std dev of one plus static wedge
disp(mean(delta-1,1));
disp(std(delta-1,1,1));

%% Scatter Plots

%Figure 3(a)
figure 
scatter(LD_Q,LD_MRT,2000*max(wty(1:N),0.01),'filled')
hold on
line([-1 1],[-1 1],'Color','k')
xlabel('$\log(\mathcal{Q}_T/\mathcal{Q}_1)$','FontSize',20,'Interpreter','Latex')
ylabel('$\log(\tilde \mathcal{Q}_T/\tilde \mathcal{Q}_1)$','FontSize',20,'Interpreter','Latex')
set(gca,'FontSize',20)
exportgraphics(gcf, fullfile([prefix 'Figure3a.pdf']));


%Figure 3(b)
figure 
scatter(std_FD_Q,std_FD_MRT,2000*max(wty(1:N),0.01),'filled')
hold on
line([0 .122],[0 .122],'Color','k')
xlim([0 0.122])
ylim([0 0.122])
xlabel('std$(\Delta \log \mathcal{Q})$','FontSize',20,'Interpreter','Latex')
ylabel('std$(\Delta \log \tilde \mathcal{Q})$','FontSize',20,'Interpreter','Latex')
set(gca,'FontSize',20)
exportgraphics(gcf, fullfile([prefix 'Figure3b.pdf']));

%Figure 4(a)
%Correlation with Qtilde
xl = [0 5]; %horizontal axis range (log thousands)
figure
scatter(log(Ypc),rho_CCstar_MRT,2000*max(wty(1:N),0.01),'filled')
hold on
b = lscov([ones(N,1) log(Ypc')],rho_CCstar_MRT',wty(1:N)); %fitted line, weighted by GDP (marker sizes)
plot(xl,b(1)+b(2)*xl,'k','LineWidth',1.5)
xlim(xl)
ylim([-1 1])
xlabel('Log PPP GDP per capita','FontSize',20,'Interpreter','Latex')
ylabel('corr$(\Delta \log\left(C/C^\ast\right),\Delta \log \tilde\mathcal{Q})$','FontSize',20,'Interpreter','Latex')
set(gca,'FontSize',20)
exportgraphics(gcf, fullfile([prefix 'Figure4a.pdf']));

%Figure 4(b)
%Correlation with Q
figure
scatter(log(Ypc),rho_CCstar_Q,2000*max(wty(1:N),0.01),'filled')
hold on
b = lscov([ones(N,1) log(Ypc')],rho_CCstar_Q',wty(1:N)); %fitted line, weighted by GDP (marker sizes)
plot(xl,b(1)+b(2)*xl,'k','LineWidth',1.5)
xlim(xl)
ylim([-1 1])
xlabel('Log PPP GDP per capita','FontSize',20,'Interpreter','Latex')
ylabel('corr$\left(\Delta \log\left(C/C^\ast\right),\Delta \log \mathcal{Q}\right)$','FontSize',20,'Interpreter','Latex')
set(gca,'FontSize',20)
exportgraphics(gcf, fullfile([prefix 'Figure4b.pdf']));


%% Summary: correlation of each measure with log income per capita
%disp(['corr(log Ypc, rho_Q)   = ' num2str(corr(log(Ypc'),rho_CCstar_Q'),3)])
%disp(['corr(log Ypc, rho_MRT) = ' num2str(corr(log(Ypc'),rho_CCstar_MRT'),3)])
Xd = [ones(N,1) log(Ypc')];
b_Q = [Xd\rho_CCstar_Q' lscov(Xd,rho_CCstar_Q',wty(1:N))];
b_MRT = [Xd\rho_CCstar_MRT' lscov(Xd,rho_CCstar_MRT',wty(1:N))];
disp(['slope rho_Q:   unweighted = ' num2str(b_Q(2,1),3) ', weighted = ' num2str(b_Q(2,2),3)])
disp(['slope rho_MRT: unweighted = ' num2str(b_MRT(2,1),3) ', weighted = ' num2str(b_MRT(2,2),3)])

%Figure 5(a)
figure 
scatter(LD_Psi,LD_Lambda,2000*max(wty(1:N),0.01),'filled')
hold on
line([-1.7 2.6],[-1.7 2.6],'Color','k')
xlim([-1.7 2.6])
ylim([-1.7 2.6])
xlabel('$\log\left(\frac{1+\psi_T}{1+\psi_1}\right)$','FontSize',20,'Interpreter','Latex')
ylabel('$\log\left(\frac{1+\lambda_T}{1+\lambda_1}\right)$','FontSize',20,'Interpreter','Latex')
set(gca,'FontSize',20)
exportgraphics(gcf, fullfile([prefix 'Figure5a.pdf']));

%Figure 5(b)
figure 
scatter(std_FD_Psi,std_FD_Lambda,2000*max(wty(1:N),0.01),'filled')
hold on
line([0 .4],[0 .4],'Color','k')
xlim([0 0.4])
ylim([0 0.4])
xlabel('std$\left(\Delta \log\left(1+\psi\right)\right)$','FontSize',20,'Interpreter','Latex')
ylabel('std$\left(\Delta \log\left(1+\lambda\right)\right)$','FontSize',20,'Interpreter','Latex')
set(gca,'FontSize',20)
exportgraphics(gcf, fullfile([prefix 'Figure5b.pdf']));



%% Correlation Scatter 

%Figure 6(b)
figure 
scatter(rho_CCstar_Q,rho_CCstar_MRT,2000*max(wty(1:N),0.01),'filled')
hold on
line([-1 1],[-1 1],'Color','k')
xlim([-1 1])
ylim([-1 1])
xlabel('corr$\left(\Delta \log\left(C/C^\ast\right),\Delta \log \mathcal{Q}\right)$','FontSize',20,'Interpreter','Latex')
ylabel('corr$(\Delta \log\left(C/C^\ast\right),\Delta \log \tilde\mathcal{Q})$','FontSize',20,'Interpreter','Latex')
set(gca,'FontSize',20)
exportgraphics(gcf, fullfile([prefix 'Figure6b.pdf']));



%% Histogram

%Figure 6(a)
figure 
h1 = histogram(Moments(:,3), 'Binedges',[-1 -0.75 -0.5 -0.25 0 0.25 0.5 0.75 1],'FaceColor', '#0072BD', 'FaceAlpha', 0.6,'Normalization','probability');
hold on;
h2 = histogram(Moments(:,4), 'Binedges',[-1 -0.75 -0.5 -0.25 0 0.25 0.5 0.75 1],'FaceColor', '#D95319', 'FaceAlpha', .6,'Normalization','probability');



legend('corr$\left(\Delta \log\left(C/C^\ast\right),\Delta \log \mathcal{Q} \right)$','corr$(\Delta \log\left(C/C^\ast\right),\Delta \log \tilde\mathcal{Q} )$','Location','Northwest','FontSize',15,'Interpreter','Latex')
legend('boxoff')
yl = ylim; 
ylim([yl(1) 1.05*yl(2)]);
set(gca,'YTick',[],'FontSize',20)
exportgraphics(gcf, fullfile([prefix 'Figure6a.pdf']));

%% Correlations
disp(mean([rho_CCstar_Q(:),rho_CCstar_MRT(:)]))

%% Time Series of Wedges
%Figure 7(a)
figure
for ii = 1:9
    i = I(ii);
    subplot(3,3,ii)
     h1 = plot(time,log(Psi_hat(:,i)),'LineWidth',1);
    hold on
    h2 = plot(time,log(Lambda_hat(:,i)),'--','LineWidth',1);
    h3 = plot(time,log(Delta_hat(:,i)),'.-','LineWidth',1);
    title(ID(i))
    set(gca,'FontSize',15)
end
h = [h1;h2;h3]; 
lg = legend(h,{'$\log(1+\psi)$','$\log(1+\lambda)$','$\log(1+\delta)$'},'Interpreter','Latex','Orientation','Horizontal','Location','Southoutside','Fontsize',17);
legend('boxoff')
pos = lg.Position;
lg.Position = [0.3, 0, 0.6, pos(4)];
exportgraphics(gcf, fullfile([prefix 'Figure7a.pdf']));

%Figure 7(b)
figure
for ii = 1:9
    i = I(ii);
    subplot(3,3,ii)
    h1 = plot(time(2:end),dPsi(:,i),'Linewidth',1);
    hold on
    h2 = plot(time(2:end),dLambda(:,i),'--','Linewidth',1);
    h3 = plot(time(2:end),dDelta(:,i),'.-','Linewidth',1);
    title(ID(i))
    set(gca,'FontSize',15)
end
h = [h1;h2;h3]; 
lg = legend(h,{'$\Delta \log(1+\psi)$','$\Delta \log(1+\lambda)$','$\Delta \log(1+\delta)$'},'Interpreter','Latex','Orientation','Horizontal','Location','Southoutside','Fontsize',17);
legend('boxoff')
pos = lg.Position;
lg.Position = [0.3, 0, 0.6, pos(4)];
exportgraphics(gcf, fullfile([prefix 'Figure7b.pdf']));


%% Welfare

%Table 2 top panel column 1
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
disp("Zero lambda")
disp(SummaryTable)

%Table 2 top panel column 2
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
disp("Linear Trend lambda")
disp(SummaryTable)

%Table 2 bottom panel column 1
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
disp("Zero Psi")
disp(SummaryTable)

%Table 2 bottom panel column 2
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
disp("Linear Trend Psi")
disp(SummaryTable)


%Figure 8(a)
id = I;
[WF_a,id_sorted] = sort(WF(id,1),'descend');
Tau_a = Tau_SPP(id(id_sorted),1);
WF_b = WF(id(id_sorted),2);
Tau_b = Tau_SPP(id(id_sorted),2);
bars = categorical(cset(id_sorted)); %names of bars
bars = reordercats(bars,cset(id_sorted)); %preseve the order

figure
bar(bars,[WF_a Tau_a],1,'FaceColor','flat')
ylabel('$\Delta$ Permanent Consumption, \%','FontSize',20,'Interpreter','Latex')
legend('$\psi$','$\lambda$','FontSize',20,'Interpreter','Latex')
legend('boxoff')
set(gca,'FontSize',15)
exportgraphics(gcf, fullfile([prefix 'Figure8a.pdf']));

%Figure 8(b)
figure
bar(bars,[WF_b Tau_b],1,'FaceColor','flat')
yl = ylim; 
ylim([-1 yl(2)]);
ylabel('$\Delta$ Permanent Consumption, \%','FontSize',20,'Interpreter','Latex')
legend('$\psi$','$\lambda$','FontSize',20,'Interpreter','Latex')
legend('boxoff')
set(gca,'FontSize',15)
exportgraphics(gcf, fullfile([prefix 'Figure8b.pdf']));



%% Decentralization


P_FF_hat = P_HH_hat.*P_FH_hat(:,:,2)./P_FH_hat(:,:,1);


% standard deviation across all time 
std_PFPH= std(log(P_FH_hat(:,:,1)),1,1); 
std_PFstarPHstar= std(log(P_FH_hat(:,:,2)),1,1);
std_LOP_H= std(log(P_HH_hat),1,1);
std_LOP_F= std(log(P_FF_hat),1,1);
std_delta= std(log(Delta_hat),1,1);


%Correlation with Q
X=log(P_FH_hat(:,:,1));
Y=log(Q_hat(:,:,2));
rho_PFPH_Q = arrayfun(@(i) corr(X(:,i), Y(:,i)), 1:size(X,2));

X=log(P_FH_hat(:,:,2));
rho_PFstarPHstar_Q = arrayfun(@(i) corr(X(:,i), Y(:,i)), 1:size(X,2));

X=log(P_HH_hat(:,:,1));
rho_LOP_H_Q = arrayfun(@(i) corr(X(:,i), Y(:,i)), 1:size(X,2));

X=log(P_FF_hat);
rho_LOP_F_Q = arrayfun(@(i) corr(X(:,i), Y(:,i)), 1:size(X,2));

X=log(Delta_hat);
rho_delta_Q = arrayfun(@(i) corr(X(:,i), Y(:,i)), 1:size(X,2));


%correlation with psi 
X=log(P_FH_hat(:,:,1));
Y=log(Psi_hat);
rho_PFPH_psi = arrayfun(@(i) corr(X(:,i), Y(:,i)), 1:size(X,2));

X=log(P_FH_hat(:,:,2));
rho_PFstarPHstar_psi = arrayfun(@(i) corr(X(:,i), Y(:,i)), 1:size(X,2));

X=log(P_HH_hat(:,:,1));
rho_LOP_H_psi = arrayfun(@(i) corr(X(:,i), Y(:,i)), 1:size(X,2));

X=log(P_FF_hat);
rho_LOP_F_psi = arrayfun(@(i) corr(X(:,i), Y(:,i)), 1:size(X,2));

X=log(Delta_hat);
rho_delta_psi = arrayfun(@(i) corr(X(:,i), Y(:,i)), 1:size(X,2));


% Create summary table
Variable = {'PFPH'; 'PFstarPHstar'; 'PHH'; 'PFF'; 'Delta'};
SD_mat = [std_PFPH(:), std_PFstarPHstar(:), std_LOP_H(:), std_LOP_F(:), std_delta(:)];
Std_means = mean(SD_mat)';  % mean of each column
rho_mat_Q = [rho_PFPH_Q(:), rho_PFstarPHstar_Q(:), rho_LOP_H_Q(:), rho_LOP_F_Q(:), rho_delta_Q(:)];
rho_means_Q = mean(rho_mat_Q)'; 
rho_mat_psi = [rho_PFPH_psi(:), rho_PFstarPHstar_psi(:), rho_LOP_H_psi(:), rho_LOP_F_psi(:), rho_delta_psi(:)];
rho_means_psi = mean(rho_mat_psi)'; 

SummaryTable = table(Variable, Std_means,rho_means_Q, rho_means_psi);

%Table 3 Levels
% Display
disp(SummaryTable);



%% In first differences

FD_PFPH = diff(log(P_FH_hat(:,:,1)));
FD_PFstarPHstar = diff(log(P_FH_hat(:,:,2)));
FD_LOP_H= diff(log(P_HH_hat),1,1);
FD_LOP_F= diff(log(P_FF_hat),1,1);
FD_delta= diff(log(Delta_hat),1,1);


% standard deviation 
std_FD_PFPH= std(FD_PFPH,1,1); 
std_FD_PFstarPHstar= std(FD_PFstarPHstar,1,1);
std_FD_LOP_H= std(FD_LOP_H,1,1);
std_FD_LOP_F= std(FD_LOP_F,1,1);
std_FD_delta= std(FD_delta,1,1);


%Correlation with Q
X=FD_PFPH;
Y=diff(log(Q_hat(:,:,2)));
rho_PFPH_Q = arrayfun(@(i) corr(X(:,i), Y(:,i)), 1:size(X,2));

X=FD_PFstarPHstar;
rho_PFstarPHstar_Q = arrayfun(@(i) corr(X(:,i), Y(:,i)), 1:size(X,2));

X=FD_LOP_H;
rho_LOP_H_Q = arrayfun(@(i) corr(X(:,i), Y(:,i)), 1:size(X,2));

X=FD_LOP_F;
rho_LOP_F_Q = arrayfun(@(i) corr(X(:,i), Y(:,i)), 1:size(X,2));

X=FD_delta;
rho_delta_Q = arrayfun(@(i) corr(X(:,i), Y(:,i)), 1:size(X,2));


%correlation with psi 
X=FD_PFPH;
Y=diff(log(Psi_hat));
rho_PFPH_psi = arrayfun(@(i) corr(X(:,i), Y(:,i)), 1:size(X,2));

X=FD_PFstarPHstar;
rho_PFstarPHstar_psi = arrayfun(@(i) corr(X(:,i), Y(:,i)), 1:size(X,2));

X=FD_LOP_H;
rho_LOP_H_psi = arrayfun(@(i) corr(X(:,i), Y(:,i)), 1:size(X,2));

X=FD_LOP_F;
rho_LOP_F_psi = arrayfun(@(i) corr(X(:,i), Y(:,i)), 1:size(X,2));

X=FD_delta;
rho_delta_psi = arrayfun(@(i) corr(X(:,i), Y(:,i)), 1:size(X,2));


% Create summary table
Variable = {'PFPH'; 'PFstarPHstar'; 'PHH'; 'PFF'; 'Delta'};
SD_mat = [std_FD_PFPH(:), std_FD_PFstarPHstar(:), std_FD_LOP_H(:), std_FD_LOP_F(:), std_FD_delta(:)];
Std_means = mean(SD_mat)';  % mean of each column
rho_mat_Q = [rho_PFPH_Q(:), rho_PFstarPHstar_Q(:), rho_LOP_H_Q(:), rho_LOP_F_Q(:), rho_delta_Q(:)];
rho_means_Q = mean(rho_mat_Q)'; 
rho_mat_psi = [rho_PFPH_psi(:), rho_PFstarPHstar_psi(:), rho_LOP_H_psi(:), rho_LOP_F_psi(:), rho_delta_psi(:)];
rho_means_psi = mean(rho_mat_psi)'; 

SummaryTable = table(Variable, Std_means,rho_means_Q, rho_means_psi);

%Table 3 First Differences
% Display
disp(SummaryTable);


%% Figure 9
figure
set(gcf,'Position',[100 100 555 420])
for ii = 1:9
    i = I(ii);
    subplot(3,3,ii)
    h1 = plot(time,P_HH_hat(:,i),'Linewidth',1.5);
    hold on
    h2 = plot(time,P_FH_hat(:,i,1),'Linewidth',1.5);
    h3 = plot(time,P_FH_hat(:,i,2),'Linewidth',1.5);
    h4 = plot(time,Q_hat(:,i,2),'k:','Linewidth',1.5);
    title(ID(i))
    set(gca,'FontSize',15)
end
h = [h1;h2;h3;h4]; 
lg = legend(h,{'$\mathcal{E} P_H^*/P_H$','$P_F/P_H$','$P_F^*/P_H^*$','$\mathcal{Q}$'},'Interpreter','Latex','Orientation','Horizontal','Location','Southoutside','Fontsize',17);
legend('boxoff')
pos = lg.Position;
lg.Position = [0.2, 0, 0.6, pos(4)];
exportgraphics(gcf, fullfile([prefix 'Figure9.pdf']));
