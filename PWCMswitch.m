%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%% PWCM & SWITCHING %%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clear all;
close all; 

%% two strategies corresponding to two season hypothetical models
q = 2;      % number of strategies

%% strategy 1 model --- lambda > 1
[A1,Ahat1,n,c,s,mP1,D1,P1,S1,M1,mD1,mS1,mM1] = MigModel(11); 
A = zeros(c*n,c*n,s*q); % to collect all seasonal matrices into one 

sA = zeros(c*n,c*n,q);
for ll=1:q
    sA(:,:,ll) = eye(c*n,c*n); 
end 
lambda = zeros(q,1);  % store lambda for each strategy
PWCM = zeros(q,c*n);    % store pathway contribution metrics

for kk = 1:s
    sA(:,:,1) = A1(:,:,kk)*sA(:,:,1);    % construct FAC matrix 
end
% FROM STABLE STAGE STRUCTURE ---- right eigen vector
[VV1,DD1] = eig(sA(:,:,1));
lambda(1) = DD1(1,1);
xe1 = -VV1(:,1);  
PWCM(1,:) = ones(1,c*n)*sA(:,:,1);

% store seasonal matrices for strategy 1
A(:,:,1:s) = A1; 

%% strategy 2 model --- change habitat survival in season 2 --- lambda < 1
% survival in habitat 1 x0.8 in season 2 & survival in habitat 2 x1.1
D2 = D1;
D2(:,:,2) = D2(:,:,2).*[0.8 0 1.1 0; 0 0.8 0 1.1];
S2 = S1; 
P2 = P1; 
M2 = P2.*S2; 

% construct seasonal matrices, A_k for strategy 2
mD2 = zeros(c*n,c*n,s);
for kk = 1:s
    for jj = 1:n
    E = zeros(n); E(jj,jj) = 1;     
    mD2(:,:,kk) = mD2(:,:,kk) + kron(E,D2(:,1+c*(jj-1):c*jj,kk));
    end 
end

mP2 = zeros(c*n,c*n,s);
mS2 = mP2; 
mM2 = mP2;
for kk = 1:s
    for ll = 1:c 
    E = zeros(c); E(ll,ll) = 1;  
    mP2(:,:,kk) = mP2(:,:,kk) + kron(P2(:,1+n*(ll-1):n*ll,kk),E);
    mS2(:,:,kk) = mS2(:,:,kk) + kron(S2(:,1+n*(ll-1):n*ll,kk),E);
    mM2(:,:,kk) = mM2(:,:,kk) + kron(M2(:,1+n*(ll-1):n*ll,kk),E);
    end
end

% store seasonal matrices for strategy 2
for kk = 1:s
    A(:,:,s+kk) = mD2(:,:,kk)*mM2(:,:,kk); % movement happens first
end

for kk = 1:s
    sA(:,:,2) = A(:,:,s+kk)*sA(:,:,2);    % construct FACM
end
[VV2,DD2] = eig(sA(:,:,2));
lambda(2) = DD2(1,1);
xe2 = VV2(:,1);  
PWCM(2,:) = ones(1,c*n)*sA(:,:,2);

%% Setting up the switching systems
ic = 200;     % number of initial conditions tested
Tyr = 275;     % time switching system is run for in years
Ts = Tyr*s;   % time switching system is run for in seasons

% tau controls when the switch occurs
NN = 20;
tau = zeros(1,NN);
tau(1) = 0; 

for jj = 1:NN-1
    tau(jj+1) = 0.35 + tau(jj)*(jj+1);
end

% function K
K = @(S,TAU) mod(find(S-TAU>0,1,'last')-1, q) +1; 

%%%% 5 combinations of switching systems using MA and RT style ULs
%%%% RUN THREE TIMES: (1) measurements in habitat 1; (2) measurements in
%%%% habitat 2; and (3) measurements in both habitats. 
nC = 3;      % number of obs matrices used 
nULc = 5;    % number of (combo) update laws used
nSS = nC*nULc;    % number of switching systems used 
nSSC1 = [1,4,7,10,13];
nSSC2 = [2,5,8,11,14];
nSSC3 = [3,6,9,12,15];

% vector to show strategy used over time 
r = zeros(Ts,ic,nSS);

% vector to show value of switching sequence s(t) over time
s_seq = zeros(Ts+1,ic,nSS);
s_seq(1,:,:) = 0.2; 

%define desirable threshold for switch strategy
Des = 3;

%% initial population vectors

%vector to show population structure over time
x = zeros(c*n,Ts+1,ic);
sumx = zeros(Ts+1,ic,nSS); % store ||x(t)||
y = sumx; % store ||y(t)||

% % generate the 200 ics
% for ll = 1:ic 
%     % first 100 are for stable stage structure of strat 1
%     x(:,1,ll) = xe1/sum(xe1);  
%     x(:,1,ll) = x(:,1,ll)*(0.8+(1.2-0.8).*rand);
%     sumx(1,ll,:) = sum(x(:,1,ll));
%     % others are for stable stage structure of strat 2
%     x(:,1,ic/2+ll) = xe2/sum(xe2);
%     x(:,1,ic/2+ll) = x(:,1,ll)*(0.8+(1.2-0.8).*rand);
%     sumx(1,ic/2+ll) = sum(x(:,1,ic/2+ll)); 
% end 

% load the 200 ics
load('200xicsFACM.mat');

%% Run switching system 

% moving average switching seasonally 
av_yr = 2;      % average over years
av_s = av_yr*s; % average over seasons
y_av = zeros(Ts+1,ic,nSS); % to store moving average pop sizes
minsumy = zeros(ic,nSS); %record minimum size of y over whole run
minsumx = zeros(ic,nSS); %record minimum size of x over whole run

% count of number of ics in strat 1 for all t
strat1 = zeros(Ts,nSS);
% count number of switches
nswitch = zeros(ic,nSS);
% time s becomes bound for each initial condition
sbound = zeros(ic,nSS); 

for ss = 1:nSS
    if ismember(ss,nSSC1) 
        C = [1 0 0 0; 0 1 0 0]; % measure habitat 1
    elseif ismember(ss,nSSC2)
        C = [0 0 1 0; 0 0 0 1]; % measure habitat 2
    elseif ismember(ss,nSSC3)
        C = eye(c*n);           % measuure both habitats
    end 

    for ll = 1:ic % go through initial population structures
        count_yr = 1; %count which annual cycle we are on
        sumx(1,ll,ss) = sum(x(:,1,ll)); %=||x(1)||
        y(1,ll,ss) = sum(C*x(:,1,ll)); %=||y(1)||

        for tt = 1:Ts   % seasonal time steps
            % determine which strategy we are in
            r(tt,ll,ss) = K(s_seq(tt,ll,ss), tau); % strategy used at time tt
            %count number of switches
            if tt>1 && r(tt,ll,ss)~=r(tt-1,ll,ss)
                nswitch(ll,ss) = nswitch(ll,ss) +1;
            end

            % mod(tt,ss)+1 => what season we are in at time tt
            % calculate x
            x(:,tt+1,ll) = A(:,:,(r(tt,ll,ss)-1)*s+mod(tt-1,s)+1)*x(:,tt,ll); 
            sumx(tt+1,ll,ss) = sum(x(:,tt+1,ll)); 
            y(tt+1,ll,ss) = sum(C*x(:,tt+1,ll)); %=||y(tt+1)||

            % calculate moving averages 
            if ismember(ss,[1,2,3,10,11,12,13,14,15])
            if tt < av_s    % haven't had enough time steps
                for ii= 0:tt-1
                    y_av(tt,ll,ss) = y_av(tt,ll,ss) + y(tt-ii,ll,ss);
                end
                y_av(tt,ll,ss) = y_av(tt,ll,ss)/tt;
            elseif tt >= av_s
                for ii = 0:s-1
                    y_av(tt,ll,ss) = y_av(tt,ll,ss) + y(tt-ii,ll,ss);
                end 
                y_av(tt,ll,ss) = y_av(tt,ll,ss)/av_s;
            end
            end 

            % update s sequence
            if ss <= 3 % normal MA update law
                if y_av(tt,ll,ss) == 0 || y_av(tt,ll,ss) >= Des
                    s_seq(tt+1,ll,ss) = s_seq(tt,ll,ss); 
                elseif y_av(tt,ll,ss) < Des
                    s_seq(tt+1,ll,ss) = s_seq(tt,ll,ss) +  1./y_av(tt,ll,ss); 
                end

            elseif ss <= 6 % normal RT update law
                if tt == 1 % in first time step use original switching UL
                    if y(tt,ll,ss) == 0 || y(tt,ll,ss) >= Des
                        s_seq(tt+1,ll,ss) = s_seq(tt,ll,ss);
                    elseif y(tt,ll,ss) < Des
                        s_seq(tt+1,ll,ss) = s_seq(tt,ll,ss) + 1/y(tt,ll,ss); 
                    end 
                else 
                    if y(tt,ll,ss) == 0 || y(tt,ll,ss) >= y(tt-1,ll,ss) || y(tt,ll,ss) >= Des
                        s_seq(tt+1,ll,ss) = s_seq(tt,ll,ss);
                    else 
                        s_seq(tt+1,ll,ss) = s_seq(tt,ll,ss) + 1/y(tt,ll,ss); 
                    end 
                end

            elseif ss <= 9 % RT UL comparing same seasons 
                if tt <= s % in first annual cycle use original UL
                    if y(tt,ll,ss) == 0 || y(tt,ll,ss) >= Des
                        s_seq(tt+1,ll,ss) = s_seq(tt,ll,ss);
                    elseif y(tt,ll,ss) < Des
                        s_seq(tt+1,ll,ss) = s_seq(tt,ll,ss) + 1/y(tt,ll,ss); 
                    end 
                else 
                    if y(tt,ll,ss) == 0 || y(tt,ll,ss) >= y(tt-s,ll,ss) || y(tt,ll,ss) >= Des
                        s_seq(tt+1,ll,ss) = s_seq(tt,ll,ss);
                    else 
                        s_seq(tt+1,ll,ss) = s_seq(tt,ll,ss) + 1/y(tt,ll,ss); 
                    end 
                end

            elseif ss <= 12 % normal RT with MA UL
                if tt == 1 % in first time step use normal MA UL
                    if y_av(tt,ll,ss) == 0 || y_av(tt,ll,ss) >= Des
                        s_seq(tt+1,ll,ss) = s_seq(tt,ll,ss);
                    elseif y_av(tt,ll,ss) < Des
                        s_seq(tt+1,ll,ss) = s_seq(tt,ll,ss) + 1/y_av(tt,ll,ss); 
                    end 
                else 
                    if y_av(tt,ll,ss) == 0 || y_av(tt,ll,ss) >= y_av(tt-1,ll,ss) || y_av(tt,ll,ss) >= Des
                        s_seq(tt+1,ll,ss) = s_seq(tt,ll,ss);
                    else 
                        s_seq(tt+1,ll,ss) = s_seq(tt,ll,ss) + 1/y_av(tt,ll,ss); 
                    end 
                end 

            elseif ss <= 15 % seasonal RT with MA UL
                if tt <= s % in first annual cycle use normal MA UL
                    if y_av(tt,ll,ss) == 0 || y_av(tt,ll,ss) >= Des
                        s_seq(tt+1,ll,ss) = s_seq(tt,ll,ss);
                    elseif y_av(tt,ll,ss) < Des
                        s_seq(tt+1,ll,ss) = s_seq(tt,ll,ss) + 1/y_av(tt,ll,ss); 
                    end 
                else 
                    if y_av(tt,ll,ss) == 0 || y_av(tt,ll,ss) >= y_av(tt-s,ll,ss) || y_av(tt,ll,ss) >= Des
                        s_seq(tt+1,ll,ss) = s_seq(tt,ll,ss);
                    else 
                        s_seq(tt+1,ll,ss) = s_seq(tt,ll,ss) + 1/y_av(tt,ll,ss); 
                    end 
                end
            end 

            % calculate the number of ics in strategy 1 for all t
            strat1(tt,ss) = nnz(r(tt,:,ss)==1);

            if tt == Ts
                % find time s becomes bounded  
                sbound(ll,ss) = find(s_seq(:,ll,ss)==s_seq(Ts,ll,ss),1);
            end 
                
        end
        minsumy(ll,ss) = min(y(:,ll,ss));
        minsumx(ll,ss) = min(sumx(:,ll,ss));
    end 
end

%% check all runs have found a solution

finalx = zeros(ic,nSS);
finalx(:,:) = sumx(Ts+1,:,:);
minfinalx = min(finalx);

if min(minfinalx) < 3
    fprintf('not all runs have found a solution, increase Tyr')
else 
    fprintf('all runs have found a solution')
end 

%% create plots 

% tools for creating plots
linS = {':','-','--'};             % set line styles
linC = [0    0.4470    0.7410;
    0.8500    0.3250    0.0980;
    0.9290    0.6940    0.1250;
    0.4940    0.1840    0.5560;
    0.4660    0.6740    0.1880];    % set line colours

% % create shading for s_seq graph to show which strategy we are in
% figure(3);
% for ii = 1:5
%     if mod(ii,2)
%         rectangle('Position',[-0.5 tau(ii) Ts+1 tau(ii+1)], 'EdgeColor',[1 1 1], 'FaceColor',[1 1 1])
%         hold on
%     else
%         rectangle('Position',[-0.5 tau(ii) Ts+1 tau(ii+1)], 'EdgeColor',[0.9 0.9 0.9], 'FaceColor',[0.9 0.9 0.9])
%         hold on
%     end
% end

mean_x = zeros(Ts+1,nSS);
mean_y = mean_x;
mean_s = mean_x;

for ss = 1:nSS
    % calculate mean x(t), y(t) and s_seq(t) for each switching system ss
    mean_x(:,ss) = mean(sumx(:,:,ss)');
    mean_y(:,ss) = mean(y(:,:,ss)');
    mean_s(:,ss) = mean(s_seq(:,:,ss)');     
    
    % plot mean x(t)
    figure(1)
    plot(0:Ts,mean_x(:,ss),'LineStyle',linS{mod(ss,3)+1},'Color',linC(ceil(ss/3),:),'LineWidth',1);
    % set(gca,'fontsize',14, 'XTick', 0:Ts/5:Ts+1, 'YScale', 'log');
    set(gca,'fontsize',14, 'XScale', 'log', 'YScale', 'log');
    xlabel('$\log(t)$','fontsize',14,Interpreter='latex')
    ylabel('$\log(\|x(t)\|)$','fontsize',14,Interpreter='latex')
    %y_up(ll) = 1.1*max(mean_x(:,:,ss));
    hold on

    % plot mean y(t) = Cx(t)
    figure(2)
    plot(0:Ts,mean_y(:,ss),'LineStyle',linS{mod(ss,3)+1},'Color',linC(ceil(ss/3),:),'LineWidth',1);
    % set(gca,'fontsize',14, 'XTick', 0:Ts/5:Ts+1, 'YScale', 'log');
    set(gca,'fontsize',14, 'XScale', 'log', 'YScale', 'log');
    xlabel('$\log(t)$','fontsize',14,Interpreter='latex')
    ylabel('$\log(\|y(t)\|)$','fontsize',14,Interpreter='latex')
    %y_up(ll) = 1.1*max(mean_y(:,:,ss));
    hold on

    % plot mean s_seq(t) % on shaded plot to show strategy we are in
    figure(3)
    plot(0:Ts,mean_s(:,ss),'LineStyle',linS{mod(ss,3)+1},'Color',linC(ceil(ss/3),:),'LineWidth',1);
    %set(gca,'fontsize',14, 'XTick', 0:Ts/5:Ts+1, 'YScale', 'log');
    set(gca,'fontsize',14, 'XScale', 'log', 'YScale', 'log');
    xlabel('$\log(t)$','fontsize',14,Interpreter='latex')
    ylabel('$\log(s(t))$','fontsize',14,Interpreter='latex')
    %y_up(ll) = 1.1*max(mean_s(:,:,ss));
    hold on

    figure(4)
    plot(0:Ts-1,(strat1(:,ss)/2),'LineStyle',linS{mod(ss,3)+1},'Color',linC(ceil(ss/3),:),'LineWidth',1);
    %set(gca,'fontsize',14, 'XTick', 0:Ts/5:Ts+1);
    set(gca,'fontsize',14, 'XScale', 'log');
    xlabel('$\log(t)$','fontsize',14,Interpreter='latex')
    ylabel('\% in Strategy 1','fontsize',14,Interpreter='latex')
    hold on

end
%%
% named legend elements
linSnames = {'C_1','C_2','C_3'};    
linCnames = {'Original MA', 'Original RT', 'Seasonal RT', 'MA & Original RT','MA and Seasonal RT'};

for ii=1:4 
    if ii == 3
        figure(ii)
        axis([0 Ts+1 1 3000])
    elseif ii == 4
        figure(ii)
        axis([0 Ts+1 -5 105])
    else 
        figure(ii)
        axis([0 Ts+1 10^(-1) 6000])
    end 
    figure(1)
    hold on
    % generate handles for the legend %% code adapted from stackoverflow.com/questions/43395007/is-it-possible-to-separate-the-legend-entry-line-into-two-parts-in-matlab
    h = [];
    for jj = 5:-1:1
        h(numel(linS)+ jj) = plot(0,0,'Color',linC(jj,:),'LineStyle','-');
    end
    for jj = numel(linS):-1:1
        h(jj) = plot(0,0,'Color','k','LineStyle',linS{mod(jj,3)+1});
    end 
    hold off
    legend(h,[linSnames linCnames],'Location','northwest');
end 

%% 
strat100 = zeros(nSS,1);
for ss = 1:nSS
    if ss == 7 || ss == 8 % never switched 
        strat100(ss) = 0; 
    else
        strat100(ss) = find(strat1(:,ss)<200,1,'last');
    end 
end 

%% Summary plots -- by switching system

figure(5)
boxplot(nswitch);
xlabel('Switching System','fontsize',14,Interpreter='latex')
ylabel('Number of switches','fontsize',14,Interpreter='latex')

figure(6)
boxplot(minsumy)
xlabel('Switching System','fontsize',14,Interpreter='latex')
ylabel('Minimum observed population size, $\|y(t)\|$','fontsize',14,Interpreter='latex')

figure(7)
boxplot(minsumx)
xlabel('Switching System','fontsize',14,Interpreter='latex')
ylabel('Minimum population size, $\|x(t)\|$','fontsize',14,Interpreter='latex')

figure(8)
boxplot(sbound)
xlabel('Switching System','fontsize',14,Interpreter='latex')
ylabel('Time for $s(t)$ to converge','fontsize',14,Interpreter='latex')
yscale('log')

%% Summary plots -- by Update Law (combo) used
% to store time for s to be bounded grouping switching systems by UL
sbound_ULc = zeros(nC*ic,nULc); 
% to store number of switches grouping switching systems by UL
nswitch_ULc = zeros(nC*ic,nULc);
% to store min y grouping switching systems by UL
minsumy_ULc = zeros(nC*ic,nULc);
minsumx_ULc = zeros(nC*ic,nULc); 

ii=1; % count for which ULc we are on
for ss = 1:nSS
    if ss < ii*nC 
        sbound_ULc((mod(ss,nC)-1)*ic+1:(mod(ss,nC))*ic,ii) = sbound(:,ss); 
        nswitch_ULc((mod(ss,nC)-1)*ic+1:(mod(ss,nC))*ic,ii) = nswitch(:,ss);
        minsumy_ULc((mod(ss,nC)-1)*ic+1:(mod(ss,nC))*ic,ii) = minsumy(:,ss);
        minsumx_ULc((mod(ss,nC)-1)*ic+1:(mod(ss,nC))*ic,ii) = minsumx(:,ss);
    elseif ss == ii*nC
        sbound_ULc((nC-1)*ic+1:nC*ic,ii) = sbound(:,ss); 
        nswitch_ULc((nC-1)*ic+1:nC*ic,ii) = nswitch(:,ss);
        minsumy_ULc((nC-1)*ic+1:nC*ic,ii) = minsumy(:,ss);
        minsumx_ULc((nC-1)*ic+1:nC*ic,ii) = minsumx(:,ss);

        ii = ii+1; % last ss using the ULc
    end 
end

figure(9)
boxplot(nswitch_ULc);
xlabel('Update Law','fontsize',14,Interpreter='latex')
ylabel('Number of switches','fontsize',14,Interpreter='latex')
set(gca,'TickLabelInterpreter', 'latex');
xticklabels({'MA','oRT','ssRT','MA\&oRT','MA\&ssRT'})

figure(10)
boxplot(minsumy_ULc)
xlabel('Update Law','fontsize',14,Interpreter='latex')
ylabel('Minimum observed population size, $\|y(t)\|$','fontsize',14,Interpreter='latex')
set(gca,'TickLabelInterpreter', 'latex');
xticklabels({'MA','oRT','ssRT','MA\&oRT','MA\&ssRT'})

figure(11)
boxplot(minsumx_ULc)
xlabel('Update Law','fontsize',14,Interpreter='latex')
ylabel('Minimum population size, $\|x(t)\|$','fontsize',14,Interpreter='latex')
set(gca,'TickLabelInterpreter', 'latex');
xticklabels({'MA','oRT','ssRT','MA\&oRT','MA\&ssRT'})

figure(12)
boxplot(sbound_ULc)
xlabel('Update Law','fontsize',14,Interpreter='latex')
ylabel('Time for $s(t)$ to converge','fontsize',14,Interpreter='latex')
set(gca,'TickLabelInterpreter', 'latex');
xticklabels({'MA','oRT','ssRT','MA\&oRT','MA\&ssRT'})
yscale('log')


%% Summary plots -- by observation matrix used
% to store time for s to be bounded grouping switching systems by UL
sbound_C = zeros(nULc*ic,nC); 
% to store number of switches grouping switching systems by UL
nswitch_C = zeros(nULc*ic,nC);
% to store min y grouping switching systems by UL
minsumx_C = zeros(nULc*ic,nC);
minsumy_C = zeros(nULc*ic,nC); 

ii = [1,1,1]; % count of switching systems
for ss = 1:nSS
    if ismember(ss,nSSC1) % use C1
        sbound_C((ii(1)-1)*ic+1:ii(1)*ic,1) = sbound(:,ss); 
        nswitch_C((ii(1)-1)*ic+1:ii(1)*ic,1) = nswitch(:,ss);
        minsumy_C((ii(1)-1)*ic+1:ii(1)*ic,1) = minsumy(:,ss);
        minsumx_C((ii(1)-1)*ic+1:ii(1)*ic,1) = minsumx(:,ss);

        ii(1) = ii(1) +1; 

    elseif ismember(ss,nSSC2)   % use C2
        sbound_C((ii(2)-1)*ic+1:ii(2)*ic,2) = sbound(:,ss); 
        nswitch_C((ii(2)-1)*ic+1:ii(2)*ic,2) = nswitch(:,ss);
        minsumy_C((ii(2)-1)*ic+1:ii(2)*ic,2) = minsumy(:,ss);
        minsumx_C((ii(2)-1)*ic+1:ii(2)*ic,2) = minsumx(:,ss);

        ii(2) = ii(2) +1; 
    else % use C3
        sbound_C((ii(3)-1)*ic+1:ii(3)*ic,3) = sbound(:,ss); 
        nswitch_C((ii(3)-1)*ic+1:ii(3)*ic,3) = nswitch(:,ss);
        minsumy_C((ii(3)-1)*ic+1:ii(3)*ic,3) = minsumy(:,ss);
        minsumx_C((ii(3)-1)*ic+1:ii(3)*ic,3) = minsumx(:,ss);

        ii(3) = ii(3) +1; 
    end
end

% for ss=1:nSS
%     if mod(ss,nC) == 0 
%         sbound_C((ii(1)-1)*ic+1:ii(1)*ic,1) = sbound(:,ss); 
%         nswitch_C((ii(1)-1)*ic+1:ii(1)*ic,1) = nswitch(:,ss);
%         minsumy_C((ii(1)-1)*ic+1:ii(1)*ic,1) = minsumy(:,ss);
%         minsumx_C((ii(1)-1)*ic+1:ii(1)*ic,1) = minsumx(:,ss);
%     else
%         sbound_C((ii(1)-1)*ic+1:ii(1)*ic,mod(ss,nC)) = sbound(:,ss); 
%         nswitch_C((ii(1)-1)*ic+1:ii(1)*ic,mod(ss,nC)) = nswitch(:,ss);
%         minsumy_C((ii(1)-1)*ic+1:ii(1)*ic,mod(ss,nC)) = minsumy(:,ss);
%         minsumx_C((ii(1)-1)*ic+1:ii(1)*ic,mod(ss,nC)) = minsumx(:,ss);
%     end
% end

figure(13)
boxplot(nswitch_C);
xlabel('Observation Matrix','fontsize',14,Interpreter='latex')
ylabel('Number of switches','fontsize',14,Interpreter='latex')
set(gca,'TickLabelInterpreter', 'latex');
xticklabels({'$C_1$', '$C_2$','$C_3$'})

figure(14)
boxplot(minsumy_C)
xlabel('Observation Matrix','fontsize',14,Interpreter='latex')
ylabel('Minimum observed population size, $\|y(t)\|$','fontsize',14,Interpreter='latex')
set(gca,'TickLabelInterpreter', 'latex');
xticklabels({'$C_1$', '$C_2$','$C_3$'})

figure(15)
boxplot(minsumx_C)
xlabel('Observation Matrix','fontsize',14,Interpreter='latex')
ylabel('Minimum population size, $\|x(t)\|$','fontsize',14,Interpreter='latex')
set(gca,'TickLabelInterpreter', 'latex');
xticklabels({'$C_1$', '$C_2$','$C_3$'})

figure(16)
boxplot(sbound_C)
xlabel('Observation Matrix','fontsize',14,Interpreter='latex')
ylabel('Time for $s(t)$ to converge','fontsize',14,Interpreter='latex')
set(gca,'TickLabelInterpreter', 'latex');
xticklabels({'$C_1$', '$C_2$','$C_3$'})
%yscale('log')