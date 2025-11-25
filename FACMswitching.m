%%%%%%%%%%%%%%%%%%%%%%%%%%%% SWITCHING PAPER 2 %%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%% FULL ANNUAL CYCLE MATRIX MODELS %%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%% HYPOTHETICAL MODEL %%%%%%%%%%%%%%%%%%%%%%%%%%%%

clear all;
close all; 

%% four season hypothetical model

q = 3;      % number of strategies
T = 15;     % time switching season is run for 
ic = 3;     % number of initial conditions tested

% strategy 1 model --- lambda > 1
[A,Ahat,n,c,s,mP,D,P,S,M,mD,mS,mM] = MigModel(10);  
dim = c*n;

sA = zeros(dim,dim,q);  % to store annual cycle matrix for each strat
for ii=1:3
    sA(:,:,ii) = eye(dim,dim); 
end 
lambda = zeros(q,1);  % store lambda for each strategy

for kk = 1:s
    sA(:,:,1) = A(:,:,kk)*sA(:,:,1);    % construct FACM
end
lambda(1) = max(eig(sA(:,:,1))); 

%%%%%

% strategy 2 model --- lambda < 1
% movement survival halved 
D2 = D;
S2 = S.*[1 0.5 1 0.5 1 0.5; 0.5 1 0.5 1 0.5 1]; 
P2 = P; 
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
    for ii = 1:c 
    E = zeros(c); E(ii,ii) = 1;  
    mP2(:,:,kk) = mP2(:,:,kk) + kron(P2(:,1+n*(ii-1):n*ii,kk),E);
    mS2(:,:,kk) = mS2(:,:,kk) + kron(S2(:,1+n*(ii-1):n*ii,kk),E);
    mM2(:,:,kk) = mM2(:,:,kk) + kron(M2(:,1+n*(ii-1):n*ii,kk),E);
    end
end

A2 = zeros(c*n,c*n,s);     % store s A matrices
Ahat2 = A2;                 % store s Ahat matrices 
for kk = 1:s
    A2(:,:,kk) = mD2(:,:,kk)*mM2(:,:,kk); % movement happens first
    Ahat2(:,:,kk) = mD2(:,:,kk)*mS2(:,:,kk); % movement happens first 
end

for kk = 1:s
    sA(:,:,2) = A2(:,:,kk)*sA(:,:,2);    % construct FACM
end
lambda(2) = max(eig(sA(:,:,2))); 
    
%%%%%

% strategy 3 model --- lambda < 1
% movement survival and fecundity halved 
D3 = D.*[0.5 0.5 0.5 0.5 0.5 0.5; 1 1 1 1 1 1; 1 1 1 1 1 1]; 
S3 = S2;
P3 = P;
M3 = P3.*S3;

% construct seasonal matrices, A_k for strategy 3
mD3 = zeros(c*n,c*n,s);
for kk = 1:s
    for jj = 1:n
    E = zeros(n); E(jj,jj) = 1;     
    mD3(:,:,kk) = mD3(:,:,kk) + kron(E,D3(:,1+c*(jj-1):c*jj,kk));
    end 
end

mP3 = zeros(c*n,c*n,s);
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

A3 = zeros(c*n,c*n,s);     % store s A matrices
Ahat3 = A3;                 % store s Ahat matrices 
for kk = 1:s
    A3(:,:,kk) = mD3(:,:,kk)*mM3(:,:,kk); % movement happens first
    Ahat3(:,:,kk) = mD3(:,:,kk)*mS3(:,:,kk); % movement happens first 
end

for kk = 1:s
    sA(:,:,3) = A3(:,:,kk)*sA(:,:,3);    % construct FACM
end
lambda(3) = max(eig(sA(:,:,3))); 

A_allstrats = [A,A2,A3];

%vector to show population structure over time
x = zeros(c*n,T+1,ic);
% % FROM STABLE STAGE STRUCTURE ---- right eigen vector
% [,x(:,1,1)] = eig(sA(:,:,1));
% [,x(:,1,2)] = eig(sA(:,:,2));  
% [,x(:,1,3)] = eig(sA(:,:,3));   x(3,1,3)=0; 
% 
% x(:,1,1) = x(:,1,1)/sum(x(:,1,1));  
%     x(:,1,1) = x(:,1,1)*(0.8+(1.2-0.8).*rand);
% x(:,1,2) = x(:,1,2)/sum(x(:,1,2));
%     x(:,1,2) = x(:,1,2)*(0.8+(1.2-0.8).*rand);
% x(:,1,3) = x(:,1,3)/sum(x(:,1,3));
%     x(:,1,3) = x(:,1,3)*(0.8+(1.2-0.8).*rand);

%x(:,1,1) = [0.994942 0.002753 0 0 0 0]; 
%x(:,1,2) = [1.135483 0.003142 0 0 0 0];
%x(:,1,3) = [0.830711 0.001147 0 0 0 0];

 x(:,1,1) = [0.995 0.00275 0 0 0 0];
 x(:,1,2) = [1.14 0.00314 0 0 0 0];
 x(:,1,3) = [0.831 0.00115 0 0 0 0];

%% Setting up the switching system 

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
r = zeros(T,ic);

% vector to show value of switching sequence s(t) over time
s_seq = zeros(T+1,ic);
s_seq(1,:) = 0.2; 

%define desirable threshold for switch strategy
Des = 10;

%% Run switching system as normal 
%%% tools for creating plots
linS = {'k--','k-','k-.'}; %set line styles
% hh = colormap(lines);
markS = {'ks','k+','kx'}; %set marker styles

for ll = 1:ic    
    for tt = 1:T
        r(tt,ll) = K(s_seq(tt,ll), tau); %strategy used at time tt. 

        x(:,tt+1,ll) = sA(:,:,r(tt,ll))*x(:,tt,ll); %stage structure of pop at time tt

        if norm(x(:,tt,ll),1) == 0 
            s_seq(tt+1,ll) = s_seq(tt,ll);
        elseif norm(x(:,tt,ll),1) < Des
            s_seq(tt+1,ll) = s_seq(tt,ll) +  1./norm(x(:,tt,ll),1); %value of switching function s at time tt 
        elseif norm(x(:,tt,ll),1) >= Des
            s_seq(tt+1,ll) = s_seq(tt,ll);
        end
    end
    
    % plot size x 
    figure(1); plot(0:T, sum(x(:,:,ll)),linS{mod(ll,3)+1},'LineWidth',1.5);
    set(gca,'fontsize',14, 'XTick', 0:T/5:T);
    xlabel('t','fontsize',14)
    ylabel('x(t)','fontsize',14)
    y_up(ll) = 1.1*max(sum(x(:,:,ll)));
    hold on

    % x on semilog plot
    figure(2); semilogy(0:T,sum(x(:,:,ll)),linS{mod(ll,3)+1},'LineWidth',1.5);
    set(gca,'fontsize',14, 'XTick', 0:T/5:T);
    xlabel('t','fontsize',14)
    ylabel('x(t)','fontsize',14)
    hold on

    % plot s
    figure(3); %semilogy(0:T,s2,'r-'); set(gca,'fontsize',12)
    plot(0:T,s_seq(:,ll),  linS{mod(ll,3)+1},'LineWidth',1.5);
    set(gca,'fontsize',14, 'XTick', 0:T/5:T);
    xlabel('t','fontsize',14)
    ylabel('s(t)','fontsize',14)
    hold on

    % plot r (strategies) 
    figure(4); 
    plot(0:T-1,r(:,ll)+1/(ic+1),markS{mod(ll,3)+1},'LineWidth',1.5);
    set(gca,'fontsize',14,'XTick', 0:T/5:T,'YTick',0.5:1:q+0.5,'YTickLabels',0:q);
    xlabel('t','fontsize',14)
    ylabel('Strategy','fontsize',14)
    ylim([1, q+1])
    hold on    
end

%% Run switching system based on average seasonal pop size 
%%% tools for creating plots
linS = {'r--','r-','r-.'}; %set line styles
% hh = colormap(lines);
markS = {'rs','r+','rx'}; %set marker styles

T2 = T*s;     % increased to record seasonal pop sizes. 
xseason = zeros(c*n,T2+1,ic); 
xseason(:,1,:) = x(:,1,:); 
r_yr = zeros(T,ic); 
s_seq_yr = zeros(T+1,ic); 
s_seq_yr(1,:) = s_seq(1,:); 
x_yr = zeros(c*n,T+1,ic); % to store average pop size for a yr
x_yr(:,1,:) = x(:,1,:);

for ll=1:ic
    count_yr = 1;   % count which annual cycle we are on
    for tt=1:T2
        if tt==(count_yr-1)*s+1     % first season of the yr
            r_yr(count_yr,ll) = K(s_seq_yr(count_yr,ll), tau); % strategy for whole yr
            
            xseason(:,tt+1,ll) = A_allstrats(:,c*n*(r_yr(count_yr,ll)-1)+1:c*n*r_yr(count_yr,ll),1)*xseason(:,tt,ll);
            
            x_yr(:,count_yr+1,ll) = xseason(:,tt+1,ll);
        else            
            k = tt - ((count_yr-1)*s); % which season of the yr we are in
            
            xseason(:,tt+1,ll) = A_allstrats(:,c*n*(r_yr(count_yr,ll)-1)+1:c*n*r_yr(count_yr,ll),k)*xseason(:,tt,ll);
            
            x_yr(:,count_yr+1,ll) = x_yr(:,count_yr+1,ll)+xseason(:,tt+1,ll);
            
            if k==s                     % in last season of the yr       
                % calculate average pop vector for the yr 
                x_yr(:,count_yr+1,ll) = x_yr(:,count_yr+1,ll)/s; 
                
                % evaluate switching system
                if norm(x_yr(:,count_yr+1,ll),1) == 0 
                    s_seq_yr(count_yr+1,ll) = s_seq_yr(count_yr,ll);
                elseif norm(x_yr(:,count_yr+1,ll),1) < Des
                    s_seq_yr(count_yr+1,ll) = s_seq_yr(count_yr,ll) +  1./norm(x_yr(:,count_yr+1,ll),1); %value of switching function s at time tt 
                elseif norm(x_yr(:,count_yr+1,ll),1) >= Des
                    s_seq_yr(count_yr+1,ll) = s_seq_yr(count_yr,ll);
                end
                
                count_yr = count_yr+1;  % increase count of the yr
            end
        end         
    end
    
    % plot size x 
    figure(1); plot(linspace(0,T,T2+1), sum(xseason(:,:,ll)),linS{mod(ll,3)+1},'LineWidth',1.5);
    set(gca,'fontsize',14, 'XTick', 0:T/5:T);
    xlabel('t','fontsize',14)
    ylabel('x(t)','fontsize',14)
    y_up(ll) = 1.1*max(sum(xseason(:,:,ll)));
    hold on

    % x on semilog plot
    figure(2); semilogy(linspace(0,T,T2+1), sum(xseason(:,:,ll)),linS{mod(ll,3)+1},'LineWidth',1.5);
    set(gca,'fontsize',14, 'XTick', 0:T/5:T);
    xlabel('t','fontsize',14)
    ylabel('x(t)','fontsize',14)
    hold on

    % plot s
    figure(3); %semilogy(0:T,s2,'r-'); set(gca,'fontsize',12)
    plot(0:T,s_seq_yr(:,ll),  linS{mod(ll,3)+1},'LineWidth',1.5);
    set(gca,'fontsize',14, 'XTick', 0:T/5:T);
    xlabel('t','fontsize',14)
    ylabel('s(t)','fontsize',14)
    hold on

    % plot r (strategies) 
    figure(4); 
    plot(0:T-1,r_yr(:,ll)+2/(ic+1),markS{mod(ll,3)+1},'LineWidth',1.5);
    set(gca,'fontsize',14,'XTick', 0:T/5:T,'YTick',0.5:1:q+0.5,'YTickLabels',0:q);
    xlabel('t','fontsize',14)
    ylabel('Strategy','fontsize',14)
    ylim([1, q+1])
    hold on
end

%% Run switching switching system based on min seasonal x
%%% tools for creating plots
linS = {'b--','b-','b-.'}; %set line styles
% hh = colormap(lines);
markS = {'bs','b+','bx'}; %set marker styles

T2 = T*s;     % increased to record seasonal pop sizes. 
xseasonmin = zeros(c*n,T2+1,ic); 
xseasonmin(:,1,:) = x(:,1,:); 
r_yrmin = zeros(T,ic); 
s_seq_yrmin = zeros(T+1,ic); 
s_seq_yrmin(1,:) = s_seq(1,:); 
x_min = zeros(1,T,ic);
x_min(:,1,:) = sum(x(:,1,:));

for ll=1:ic
    count_yr = 1;   % count which annual cycle we are on
    for tt=1:T2
        if tt==(count_yr-1)*s+1     % first season of the yr
            r_yrmin(count_yr,ll) = K(s_seq_yrmin(count_yr,ll), tau); % strategy for whole yr
            
            xseasonmin(:,tt+1,ll) = A_allstrats(:,c*n*(r_yrmin(count_yr,ll)-1)+1:c*n*r_yrmin(count_yr,ll),1)*xseasonmin(:,tt,ll);
            
            x_min(:,count_yr+1,ll) = sum(xseasonmin(:,tt+1,ll)); 
    
        else            
            k = tt - ((count_yr-1)*s); % which season of the yr we are in
            
            xseasonmin(:,tt+1,ll) = A_allstrats(:,c*n*(r_yrmin(count_yr,ll)-1)+1:c*n*r_yrmin(count_yr,ll),k)*xseasonmin(:,tt,ll);
            
            x_min(:,count_yr+1,ll) = min(x_min(:,count_yr+1,ll),sum(xseasonmin(:,tt+1,ll)));
            
            if k==s                     % in last season of the yr                      
                % evaluate switching system
                if x_min(:,count_yr+1,ll) == 0 
                    s_seq_yrmin(count_yr+1,ll) = s_seq_yrmin(count_yr,ll);
                elseif x_min(:,count_yr+1,ll) < Des
                    s_seq_yrmin(count_yr+1,ll) = s_seq_yrmin(count_yr,ll) +  1./x_min(:,count_yr+1,ll); %value of switching function s at time tt 
                elseif x_min(:,count_yr+1,ll) >= Des
                    s_seq_yrmin(count_yr+1,ll) = s_seq_yrmin(count_yr,ll);
                end
                
                count_yr = count_yr+1;  % increase count of the yr
            end
        end         
    end
    
    % plot size x 
    figure(1); plot(linspace(0,T,T2+1), sum(xseasonmin(:,:,ll)),linS{mod(ll,3)+1},'LineWidth',1.5);
    set(gca,'fontsize',14, 'XTick', 0:T/5:T);
    xlabel('t','fontsize',14)
    ylabel('x(t)','fontsize',14)
    y_up(ll) = 1.1*max(sum(xseasonmin(:,:,ll)));
    hold on

    % x on semilog
    figure(2); semilogy(linspace(0,T,T2+1), sum(xseasonmin(:,:,ll)),linS{mod(ll,3)+1},'LineWidth',1.5);
    set(gca,'fontsize',14, 'XTick', 0:T/5:T);
    xlabel('t','fontsize',14)
    ylabel('x(t)','fontsize',14)
    y_up(ll) = 1.1*max(sum(xseasonmin(:,:,ll)));
    hold on

    % plot s
    figure(3); %semilogy(0:T,s2,'r-'); set(gca,'fontsize',12)
    plot(0:T,s_seq_yrmin(:,ll),  linS{mod(ll,3)+1},'LineWidth',1.5);
    set(gca,'fontsize',14, 'XTick', 0:T/5:T);
    xlabel('t','fontsize',14)
    ylabel('s(t)','fontsize',14)
    hold on

    % plot r (strategies) 
    figure(4); 
     plot(0:T-1,r_yrmin(:,ll)+3/(ic+1),markS{mod(ll,3)+1},'LineWidth',1.5);
    set(gca,'fontsize',14,'XTick', 0:T/5:T,'YTick',0.5:1:q+0.5,'YTickLabels',0:q);
    xlabel('t','fontsize',14)
    ylabel('Strategy','fontsize',14)
    ylim([1, q+1])
    hold on
end

figure(1)
xticks([0:2:T])
xticklabels([0:2:T])

figure(2)
xticks([0:2:T])
xticklabels([0:2:T])

figure(3)
xticks([0:2:T])
xticklabels([0:2:T])

figure(4);
for jj = 1:q
    plot(-1:T,jj*ones(1,T+2),'k-','LineWidth',1.2);
end
h=gca; h.YAxis.TickLength = [0 0];
xlim([-0.5 T])
xticks([0:2:T])
xticklabels([0:2:T])