%%%%%%%%%%%%%%%%%%%%%%%%%%%% SWITCHING PAPER 2 %%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%% FULL ANNUAL CYCLE MATRIX MODELS %%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%% HYPOTHETICAL MODEL %%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%% ALLOW SWITCHING DURING ANY SEASON %%%%%%%%%%%%%%%%%%%%

clear all 
close all 

%% four season hypothetical model

q = 3;      % number of strategies
Tyr = 30;   % time switching system is run for 
ic = 3;     % number of initial conditions tested
nSS = 3;    % number of switching systems used 

%% strategy 1 model --- lambda > 1
[A1,Ahat1,n,c,s,mP1,D1,P1,S1,M1,mD1,mS1,mM1] = MigModel(10); 
dim = c*n;
T = Tyr*s; % number of months switching system is run for
A = zeros(dim,dim,s*q); % to collect all seasonal matrices into one 
x = zeros(dim,T+1,ic); %vector to show population structure over time
obsx = zeros(T+1,ic,nSS); % vector to show total population size over time

sA = zeros(dim,dim,q);
for ii=1:3
    sA(:,:,ii) = eye(dim,dim); 
end 
lambda = zeros(q,1);  % store lambda for each strategy

for kk = 1:s
    sA(:,:,1) = A1(:,:,kk)*sA(:,:,1);    % construct FAC matrix 
end
lambda(1) = max(eig(sA(:,:,1))); 

% store seasonal matrices for strategy 1
A(:,:,1:s) = A1; 

%% strategy 2 model --- lambda < 1
% movement survival halved 
D2 = D1;
S2 = S1.*[1 0.5 1 0.5 1 0.5; 0.5 1 0.5 1 0.5 1]; 
P2 = P1; 
M2 = P2.*S2; 

% construct seasonal matrices, A_k for strategy 2
mD2 = zeros(dim,dim,s);
for kk = 1:s
    for jj = 1:n
    E = zeros(n); E(jj,jj) = 1;     
    mD2(:,:,kk) = mD2(:,:,kk) + kron(E,D2(:,1+c*(jj-1):c*jj,kk));
    end 
end

mP2 = zeros(dim,dim,s);
mS2 = mP2; 
mM2 = mP2;
for kk = 1:s
    for ii = 1:c 
    E = zeros(c); E(ii,ii) = 1;  
    mP2(:,:,kk) = mP2(:,:,kk) + kron(P2(:,1+n*(ii-1):n*ii,kk),E);
    mS2(:,:,kk) = mS2(:,:,kk) + kron(S2(:,1+n*(ii-1):n*ii,kk),E);
    mM2(:,:,kk) = mM2(:,:,kk) + kron(M2(:,1+n*(ii-1):n*ii,kk),E);
    end
end

% store seasonal matrices for strategy 2
for kk = 1:s
    A(:,:,s+kk) = mD2(:,:,kk)*mM2(:,:,kk); % movement happens first
end

for kk = 1:s
    sA(:,:,2) = A(:,:,s+kk)*sA(:,:,2);    % construct FACM
end
lambda(2) = max(eig(sA(:,:,2))); 
    
%% strategy 3 model --- lambda < 1
% movement survival and fecundity halved 
D3 = D1.*[0.5 0.5 0.5 0.5 0.5 0.5; 1 1 1 1 1 1; 1 1 1 1 1 1]; 
S3 = S2;
P3 = P1;
M3 = P3.*S3;

% construct seasonal matrices, A_k for strategy 3
mD3 = zeros(dim,dim,s);
for kk = 1:s
    for jj = 1:n
    E = zeros(n); E(jj,jj) = 1;     
    mD3(:,:,kk) = mD3(:,:,kk) + kron(E,D3(:,1+c*(jj-1):c*jj,kk));
    end 
end

mP3 = zeros(dim,dim,s);
mS3 = mP3; 
mM3 = mP3;
for kk = 1:s
    for ii = 1:c 
    E = zeros(c); E(ii,ii) = 1;  
    mP3(:,:,kk) = mP3(:,:,kk) + kron(P3(:,1+n*(ii-1):n*ii,kk),E);
    mS3(:,:,kk) = mS3(:,:,kk) + kron(S3(:,1+n*(ii-1):n*ii,kk),E);
    mM3(:,:,kk) = mM3(:,:,kk) + kron(M3(:,1+n*(ii-1):n*ii,kk),E);
    end
end

% store seasonal matrices for strategy 3
for kk = 1:s
    A(:,:,2*s+kk) = mD3(:,:,kk)*mM3(:,:,kk); % movement happens first
end

for kk = 1:s
    sA(:,:,3) = A(:,:,2*s+kk)*sA(:,:,3);    % construct FACM
end
lambda(3) = max(eig(sA(:,:,3))); 

%x(:,1,1) = [0.994942 0.002753 0 0 0 0]; 
%x(:,1,2) = [1.135483 0.003142 0 0 0 0];
%x(:,1,3) = [0.830711 0.001147 0 0 0 0];

 x(:,1,1) = [0.995 0.00275 0 0 0 0];
 x(:,1,2) = [1.14 0.00314 0 0 0 0];
 x(:,1,3) = [0.831 0.00115 0 0 0 0];

for ll = 1:ic
    obsx(1,ll,:) = sum(x(:,1,ll));
end 

%% setting up the switching system

% tau controls when the switch occurs
NN = 20;
tau = zeros(1,NN);
tau(1) = 0; 

for jj = 1:NN-1
    tau(jj+1) = 0.35 + tau(jj)*(jj+1);
end

% function K
K = @(S,TAU) mod(find(S-TAU>0,1,'last')-1, q) +1; 

% vector to show strategy used over time 
r = zeros(T,ic,nSS);

% vector to show value of switching sequence s(t) over time
s_seq = zeros(T+1,ic,nSS);
s_seq(1,:,:) = 0.2; 

%define desirable threshold for switch strategy
Des = 10;

%% Run switching system with original switching system but time steps are seasonal 
% tools for creating plots
linS = {'k--','k-','k-.'}; %set line styles
% hh = colormap(lines);
markS = {'ks','k+','kx'}; %set marker styles

for ll = 1:ic
    ss =1; % original update law switching system 1
    for tt = 1:T % monthly time steps
        r(tt,ll,ss) = K(s_seq(tt,ll,ss),tau); % strategy used at time tt
        
        % mod(tt,ss)+1 => what season we are in at time t
        x(:,tt+1,ll) = A(:,:,(r(tt,ll,ss)-1)*s+mod(tt-1,s)+1)*x(:,tt,ll); 
        obsx(tt+1,ll,ss) = sum(x(:,tt+1,ll));

        % original switching system
        if obsx(tt,ll,ss) == 0 
            s_seq(tt+1,ll,ss) = s_seq(tt,ll,ss);
        elseif obsx(tt,ll,ss) < Des
            %value of switching function s at time tt 
            s_seq(tt+1,ll,ss) = s_seq(tt,ll,ss) +  1./obsx(tt,ll,ss); 
        elseif norm(x(:,tt,ll),1) >= Des
            s_seq(tt+1,ll,ss) = s_seq(tt,ll,ss);
        end
    end 

    % plot size x 
    figure(1); plot(0:T, obsx(:,ll,ss),linS{mod(ll,3)+1},'LineWidth',1.2);
    set(gca,'fontsize',14, 'XTick', 0:T/5:T);
    xlabel('t, years','fontsize',14)
    ylabel('x(t)','fontsize',14)
    y_up(ll) = 1.1*max(obsx(:,ll,ss));
    hold on

    % x on semilog plot
    figure(2); semilogy(0:T, obsx(:,ll,ss),linS{mod(ll,3)+1},'LineWidth',1.2);
    set(gca,'fontsize',14, 'XTick', 0:T/5:T);
    xlabel('t, years','fontsize',14)
    ylabel('x(t)','fontsize',14)
    hold on

    % plot s
    figure(3); %semilogy(0:T,s2,'r-'); set(gca,'fontsize',12)
    plot(0:T,s_seq(:,ll,ss),  linS{mod(ll,3)+1},'LineWidth',1.2);
    set(gca,'fontsize',14, 'XTick', 0:T/5:T);
    xlabel('t, years','fontsize',14)
    ylabel('s(t)','fontsize',14)
    hold on

    % plot r (strategies) 
    figure(4); 
    plot(0:T-1,r(:,ll,ss)+ss/(ic+1),markS{mod(ll,3)+1},'LineWidth',1.2);
    set(gca,'fontsize',14,'XTick', 0:T/5:T,'YTick',0.5:1:q+0.5,'YTickLabels',0:q);
    xlabel('t, years','fontsize',14)
    ylabel('Strategy','fontsize',14)
    ylim([1, q+1])
    hold on
end 

%% Run switching system based on average seasonal pop size over last year

% tools for creating plots
linS = {'r--','r-','r-.'}; %set line styles
% hh = colormap(lines);
markS = {'rs','r+','rx'}; %set marker styles

% to store moving averages -- average over s timesteps 
x_av = zeros(T,ic);

for ll = 1:ic
    ss = 2; % moving averages update law switching system 2
    for tt = 1:T % monthly time steps
        r(tt,ll,ss) = K(s_seq(tt,ll,ss),tau); % strategy used at time tt
        
        % mod(tt,ss)+1 => what season we are in at time t
        x(:,tt+1,ll) = A(:,:,(r(tt,ll,ss)-1)*s+mod(tt-1,s)+1)*x(:,tt,ll); 
        obsx(tt+1,ll,ss) = sum(x(:,tt+1,ll));

        % calculate moving averages 
        if tt < s % havent done a full yr yet
            for ii = 0:tt-1
                x_av(tt,ll) = x_av(tt,ll) + obsx(tt-ii,ll,ss);
            end 
            x_av(tt,ll) = x_av(tt,ll)/tt;
        elseif tt >= s
            for ii = 0:s-1
                x_av(tt,ll) = x_av(tt,ll) + obsx(tt-ii,ll,ss);
            end
            x_av(tt,ll) = x_av(tt,ll)/s;
        end 

        % update switching sequence
        if x_av(tt,ll) == 0 
            s_seq(tt+1,ll,ss) = s_seq(tt,ll,ss);
        elseif x_av(tt,ll) < Des
            %value of switching function s at time tt 
            s_seq(tt+1,ll,ss) = s_seq(tt,ll,ss) +  1./x_av(tt,ll); 
        elseif norm(x_av(tt,ll),1) >= Des
            s_seq(tt+1,ll,ss) = s_seq(tt,ll,ss);
        end
    end 

    % plot size x 
    figure(1); plot(0:T,obsx(:,ll,ss),linS{mod(ll,3)+1},'LineWidth',1.2);
    set(gca,'fontsize',14, 'XTick', 0:T/5:T);
    xlabel('t, years','fontsize',14)
    ylabel('x(t)','fontsize',14)
    y_up(ll) = 1.1*max(obsx(tt,ll,ss));
    hold on

    % x on semilog plot
    figure(2); semilogy(0:T, obsx(:,ll,ss),linS{mod(ll,3)+1},'LineWidth',1.2);
    set(gca,'fontsize',14, 'XTick', 0:T/5:T);
    xlabel('t, years','fontsize',14)
    ylabel('x(t)','fontsize',14)
    hold on

    % plot s
    figure(3); %semilogy(0:T,s2,'r-'); set(gca,'fontsize',12)
    plot(0:T,s_seq(:,ll,ss),  linS{mod(ll,3)+1},'LineWidth',1.2);
    set(gca,'fontsize',14, 'XTick', 0:T/5:T);
    xlabel('t, years','fontsize',14)
    ylabel('s(t)','fontsize',14)
    hold on

    % plot r (strategies) 
    figure(4); 
    plot(0:T-1,r(:,ll,ss)+ss/(ic+1),markS{mod(ll,3)+1},'LineWidth',1.2);
    set(gca,'fontsize',14,'XTick', 0:T/5:T,'YTick',0.5:1:q+0.5,'YTickLabels',0:q);
    xlabel('t, years','fontsize',14)
    ylabel('Strategy','fontsize',14)
    ylim([1, q+1])
    hold on
end 

%% Run switching system based on minimum seasonal pop size over last year
% tools for creating plots
linS = {'b--','b-','b-.'}; %set line styles
% hh = colormap(lines);
markS = {'bs','b+','bx'}; %set marker styles

% to store minimum pop over the last year period
x_min = zeros(T,ic);

for ll = 1:ic
    ss = 3; % moving averages update law switching system 2
    for tt = 1:T % monthly time steps
        r(tt,ll,ss) = K(s_seq(tt,ll,ss),tau); % strategy used at time tt
        
        % mod(tt,ss)+1 => what season we are in at time t
        x(:,tt+1,ll) = A(:,:,(r(tt,ll,ss)-1)*s+mod(tt-1,s)+1)*x(:,tt,ll); 
        obsx(tt+1,ll,ss) = sum(x(:,tt+1,ll));

        % calculate minimum pop size over the last year 
        if tt < s % havent done a full yr yet
            x_min(tt,ll) = min(obsx(1:tt,ll,ss));
        elseif tt >= s
            x_min(tt,ll) = min(obsx(tt-(s-1):tt,ll,ss));
        end 

        % update switching sequence
        if x_min(tt,ll) == 0 
            s_seq(tt+1,ll,ss) = s_seq(tt,ll,ss);
        elseif x_min(tt,ll) < Des
            %value of switching function s at time tt 
            s_seq(tt+1,ll,ss) = s_seq(tt,ll,ss) +  1./x_min(tt,ll); 
        elseif x_min(tt,ll) >= Des
            s_seq(tt+1,ll,ss) = s_seq(tt,ll,ss);
        end
    end 

    % plot size x 
    figure(1); plot(0:T,obsx(:,ll,ss),linS{mod(ll,3)+1},'LineWidth',1.2);
    set(gca,'fontsize',14, 'XTick', 0:T/5:T);
    xlabel('t, years','fontsize',14)
    ylabel('x(t)','fontsize',14)
    y_up(ll) = 1.1*max(obsx(tt,ll,ss));
    hold on

    % x on semilog plot
    figure(2); semilogy(0:T, obsx(:,ll,ss),linS{mod(ll,3)+1},'LineWidth',1.2);
    set(gca,'fontsize',14, 'XTick', 0:T/5:T);
    xlabel('t, years','fontsize',14)
    ylabel('x(t)','fontsize',14)
    hold on

    % plot s
    figure(3); %semilogy(0:T,s2,'r-'); set(gca,'fontsize',12)
    plot(0:T,s_seq(:,ll,ss),  linS{mod(ll,3)+1},'LineWidth',1.2);
    set(gca,'fontsize',14, 'XTick', 0:T/5:T);
    xlabel('t, years','fontsize',14)
    ylabel('s(t)','fontsize',14)
    hold on

    % plot r (strategies) 
    figure(4); 
    plot(0:T-1,r(:,ll,ss)+ss/(ic+1),markS{mod(ll,3)+1},'LineWidth',1.2);
    set(gca,'fontsize',14,'XTick', 0:T/5:T,'YTick',0.5:1:q+0.5,'YTickLabels',0:q);
    xlabel('t, years','fontsize',14)
    ylabel('Strategy','fontsize',14)
    ylim([1, q+1])
    hold on
end 

figure(1)
xticks([0:2*s:T])
xticklabels([0:2:Tyr])

figure(2)
xticks([0:2*s:T])
xticklabels([0:2:Tyr])

figure(3)
yscale log 
xticks([0:2*s:T])
xticklabels([0:2:Tyr])

figure(4);
for jj = 1:q
    plot(-1:T,jj*ones(1,T+2),'k-','LineWidth',1.2);
end
h=gca; h.YAxis.TickLength = [0 0];
xlim([-0.5 T])
xticks([0:2*s:T])
xticklabels([0:2:Tyr])