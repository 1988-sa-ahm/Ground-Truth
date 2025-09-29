# Ground-Truth
%%%% Part 1 %%%%
%%%% Ground Truth   %%%% Majority Voting
clc;close all;clear all
Fs = 2000;
T =1/Fs;
N = 1000;
gap = 20;              %%% for Deleting Posture Between Motions
motion = 9; % motion az 1 ta 9
npulse = 10; %،Tekrar az 1 ta 10
Tekrar = 1; % Tekrar az 1 ta 10
nstate = 10*(motion-1)+(Tekrar);
npulse = npulse-1;
w =hamming(N)';
path = mfilename('fullpath');
path = path(1:end-length(mfilename));
load([path,'Data\S1_E1_A1.mat'])
DCH = {[2 3 6],[1 2 16],[2 5 6],[7 8 11],[10 11 12 13 14],[8 11 14],[2 6 8 11 14],[5 6 8 11 14],[6 8 11]};
%x = emg(:,1);
%[b,a]=butter(2,5/Fs,'low');
%x = sqrt(x.^2);
%x = 1e5*filter(b,a,x);
l = repetition;
l = diff(l);
p = find(l>0);
q = find(l<0);  

m = 50;  %Down Sampling

%x = x(1 : m : end);
l = l(1 : m : end);

Fs = Fs/m;
t1 = [0:length(l)-1]/Fs;
t2 = t1 ; % n/(m*Fs);

%x = x*5;
l = l*5;


p = round(p/m);
n = round(q/m);
flag = 1;
LV = [];
mv=0;
md=0;
K = 1;

ThFlag = 0;           %% 0 & 1 & 2 & 3 for 4 method for thresholding on angular velocity


for k = DCH{motion}             %%%%%%%%% 11111111 DCH
    % k = 1
    d = glove(:,k);
    b = [-w(1) w(1:end-1)-w(2:end) w(end)]/(T*sum(w));
    dd = filter(b,1,d);
    v = abs(dd)';
    v = v(1 : m : end);
    d = d(1 : m : end);  
    d = d+45;
    xv = v([p(nstate):n(nstate+npulse)]);
    %var(xv)                          %%%% Varianse %%%%
    xd = d([p(nstate):n(nstate+npulse)]);
    var(xd)
%   plot(xd) 

    xv = [xv(fix(N/(2*m)):end) zeros(1,fix(N/(2*m))-1) ];

    if ThFlag==0       %%%% Variable Threshold  %%%%%
        Th(K)=mean(abs(xv)); 
    elseif ThFlag==1
         Th(K)=mean(abs(xv(xv>=2))); 
    elseif ThFlag==2
        Th(K)=20;
    else
        x = sort(xv);
        x = x(x>=0.5*max(x));
        Th(K)=mean(x);
    end

    mv=mv+xv;
    %md=md+xd;
    lv = 0*xv+1;   %%%%% Selection of Label 1 (Posture) and 2 (Motion)
    lv(xv>=Th(K)) = 2; 
    LV(K,:) = lv;
    K = K+1;
end
for ia = 1:size(LV,2)   %% Majority Voting
    lv = LV(:,ia);
    for ib = 1:2
        nu(ib) = length(find(lv==ib));
    end
    [Pnu,Inu(ia)] = max(nu);
end
Imx = Inu;
for r = [2 1]     %% Deleting the Posture Part Between the Motion Parts 
    y = find(Inu==r);
    I = find(diff(y)>1);
    Is = y(I);             
    Ie = y(I+1);            
    des = Ie-Is;             
    for k = 1:length(Is)
        if des(k)<gap
            Inu(Is(k):Ie(k)) = r;
        end
    end
end
clear xd xv;

for k = DCH{motion}                          %%%%%%%%% 22222222 DCH
    d = glove(:,k);
    b = [-w(1) w(1:end-1)-w(2:end) w(end)]/(T*sum(w));
    dd = filter(b,1,d);
    v = abs(dd)';
    d = d(1 : m : end);
    v = v(1 : m : end);
    d = d+45;
    %xx = x([p(nstate):n(nstate)]);
    xt2{flag,1} = t2([p(nstate):n(nstate+npulse)]);
    xt1{flag,1} = t1([p(nstate):n(nstate+npulse)]);
    xd{flag,1} = d([p(nstate):n(nstate+npulse)]);
    xvx = v([p(nstate):n(nstate+npulse)]);
    xl{flag,1} = l([p(nstate):n(nstate+npulse)]);
    xv{flag,1} = [xvx(fix(N/(2*m)):end) zeros(1,fix(N/(2*m))-1) ];
   
    flag=flag+1;
end
save([path,'matfile\x',num2str(ThFlag),'.mat'],'Inu','xt1','xt2','xd','xv','xl','Th','Imx')
% plot(w)
% xlabel('Sample')
% ylabel('Amplitude')
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%% Part 2 %%%%

clc;clear all;close all
path = mfilename('fullpath');
path = path(1:end-length(mfilename));
ThFlag = 0;
motion = 9;
load([path,'matfile\x',num2str(ThFlag),'.mat'])
DCH = {[2 3 6],[1 2 16],[2 5 6],[7 8 11],[10 11 12 13 14],[8 11 14],[2 6 8 11 14],[5 6 8 11 14],[6 8 11]};

f1 = 1;
f2 = 2;
s1 = 1;
s2 = 2;
for i = 1:length(DCH{motion})
    d = xd{i,1};
    v = xv{i,1};
    t1 = xt1{i,1};
    th = Th(i)    %%%% Seeing the values of thresholds on figures

    if i==4||i==8
        f1 = f1+2;
        f2 = f2+2;
        s1 = 1;
        s2 = 1;
 
    end
    figure(f1)
    subplot(4,1,s1)
    s1 = s1+1;
    plot(t1,v,'y');hold on
    plot([t1(1) t1(end)],[th th],':k')
    for j=1:length(v)        %%%%%%%%%%%% Plot 3 Fig (Channel 2,3,6)
        if v(j)>th    
            plot(t1([j j+1]),v([j j+1]),'r');
        end
    end
    text(8,th+5,['th=',num2str(th)])  %%%%%%%%% text %%%%%%%
    xlim([t1(1) t1(end)])
    ylabel(sprintf('absolute of \n angular velocity'),'Rotation',0)
    xlabel('Time (s)')
    title(['Channel',num2str(DCH{motion}(i))])
    
    figure(f2)
    subplot(4,1,s2)
    s2 = s2+1;
    plot(t1,d,'b');hold on
    for j=1:length(d)        %%%%%%% Plot 3 Fig (Channel 2,3,6)
        if  Inu(j)==2  

            plot(t1([j j+1]),d([j j+1]),'g');
        end
    end
    xlim([t1(1) t1(end)])
    ylabel('degree','Rotation',0)
    xlabel('Time (s)')
    title(['Channel',num2str(DCH{motion}(i))])
end


figure(1)
subplot(4,1,4)
plot(t1,Imx,'b');

set(gca,'YTick',[1 2])
set(gca,'YTicklabel',{'Posture','Movement'})

ylim([0.9 2.1])
xlim([t1(1) t1(end)])
 %ylabel('Majority Voting','Rotation',0)
  xlabel('Time (s)')
title('Majority Voting')

figure(2)
subplot(4,1,1)
plot(t1,Inu,'b');

set(gca,'YTick',[1 2])
set(gca,'YTicklabel',{'Posture','Movement'})


ylim([0.9 2.1])
xlim([t1(1) t1(end)])
%ylabel('Post Processing','Rotation',0)
  xlabel('Time (s)')
  title('Post Processing')

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%% Part 3 %%%%
clc;clear all;close all
path = mfilename('fullpath');
path = path(1:end-length(mfilename));
Fs = 40;
ThFlag = 0;
motion = 9;
load([path,'matfile\x',num2str(ThFlag),'.mat']);
L = xlsread([path,'matfile\Data.xlsx'],motion);
X = Fs*L;

for i = 1:size(X,1)
    x = ones(1,max(X(:))+100);
    for j = 1:2:size(X,2)-1
        x(X(i,j):X(i,j+1)) = 2;
    end
    Y(i,:) = x;
end


for i = 1:size(Y,2)
    x = Y(:,i);
    for j = 1:2
        ix(j) = length(find(x==j)); 
    end
    [x,Ix(i)] = max(ix);
end


Ix = find(abs(diff(Ix))>0)/Fs;
t1 = xt1{1,1};
I = t1(find(abs(diff(Inu))>0));


if length(Ix)>length(I)
   e = Ix(1:length(I))-I;
else
   e = Ix-I(1:length(Ix));
end
E = sum(e.^2)/length(e)


if length(Ix)>length(I)
    ac =100*corr(Ix(1:length(I))',I')
else
    ac =100*corr(Ix',I(1:length(Ix))')
end


