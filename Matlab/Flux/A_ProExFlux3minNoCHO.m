
%Hydraulic model simulator includes 2 fuel sources, 6 tanks (fat, cho, Gr,
%Gh, ATP, PCR)
%Excel downloads from this file in ExcelProExFlux3minNoCHO

clear; close all;
global iFAT iCHO iNADH iPMF iATP iPCR

IndicesFlux();

% Load Initial Conditions
pathname = 'C:\Users\Ben\Desktop\ANT Model Files\Summer 2017 ANT Model Files\Hydraulic Model\';
filename = 'LoadingFlux.xlsx';
[d] = xlsread([filename],'C3:C8');

xo = d;

% Load Parameters
[p] = xlsread([filename],'H3:H16');
param = p;

indexC = [1 3:6];
options = odeset('MaxStep',5e-2);

% Below are the initial water levels
xo(iFAT)  = 8.1;
xo(iCHO)  = 10;
xo(iNADH) = 8;
xo(iPMF)  = 8;
xo(iATP)  = 7.5;
xo(iPCR)  = 7.5;

Cetc = param(3);  % NO Ca2+ conductance of the ETC
param(3) = Cetc;

Cva = param(4);  % NO Ca2+ conductance of Complex V + ANT
param(4) = Cva;

Cck = param(7);  % Conductance of CKase pipe (independent of Ca2+)
param(7) = Cck;

Cpl = param(5);  % Conductance of the proton leak pipe (independent of Ca2+)
param(5) = Cpl;

Cel = param(6);  % Conductance of the superoxide electron leak pipe (independent of Ca2+)
param(6) = Cel;

Xatp = param(10); % X-sect area factor of the ATP tank in the region of control
param(10) = 1*Xatp;

vatp = param(12); % Constant energy-insensitive rate of ATP breakdown

Cpdh = param(2); % NO Ca2+ conductance of the glycolytic pathway
param(2) = 0*Cpdh;

Cbox = param(1);  % Conductance of the beta oxidation pathway (independent of Ca2+)
% param(1) = 0*Cbox;

Xpcr = param(11); % X-sect area factor of the PCr tank in the region of control
param(11) = 1*Xpcr;

Ex = 2; %this denotes exercising condition (Ca2+ activation)

param(2) = 0*Cpdh; %the PDH pipe is closed
param(12) = 0.03*vatp; %resting metabolic rate (fraction of Vmax)

tic
t_ib1 = 180; % resting metabolism
[t,x] = ode15s(@MetabolitesFlux,[0 t_ib1],xo,options,param);
toc

J1 = FluxesFlux(x(end,:),param);
xo = x(end,:);
x1 = x;
t1 = t;
% Required for continuous flux figures.
J1_continuous = zeros(length(t1), 8);
for i = 1:length(t1)
    J1_continuous(i, :) = FluxesFlux(x1(i,:), param);
end

% param(2) = Ex*Cpdh;
param(3) = Ex*Cetc;
param(4) = Ex*Cva;

param(12) = 0.25*vatp;

tic
t_ib2 = 180; % 3 min constant-load exercise
[t,x] = ode15s(@MetabolitesFlux,[0 t_ib2],xo,options,param);
toc

J2 = FluxesFlux(x(end,:),param);
xo = x(end,:);
x2 = x;
t2 = t;
% Required for continuous flux figures.
J2_continuous = zeros(length(t2), 8);
for i = 1:length(t2)
    J2_continuous(i, :) = FluxesFlux(x2(i,:), param);
end
param(12) = 0.50*vatp;

tic
t_ib3 = 180; % 3 min constant-load exercise
[t,x] = ode15s(@MetabolitesFlux,[0 t_ib3],xo,options,param);
toc

J3 = FluxesFlux(x(end,:),param);
xo = x(end,:);
x3 = x;
t3 = t;

% Required for continuous flux figures.
J3_continuous = zeros(length(t3), 8);
for i = 1:length(t3)
    J3_continuous(i, :) = FluxesFlux(x3(i,:), param);
end

param(12) = 0.75*vatp; %3rd ex intensity

tic
t_ib4 = 180; % 3 min constant-load exercise
[t,x] = ode15s(@MetabolitesFlux,[0 t_ib3],xo,options,param);
toc

J4 = FluxesFlux(x(end,:),param);
xo = x(end,:);
x4 = x;
t4 = t;
% Required for continuous flux figures.
J4_continuous = zeros(length(t4), 8);
for i = 1:length(t4)
    J4_continuous(i, :) = FluxesFlux(x4(i,:), param);
end
param(12) = 1.0*vatp;

tic
t_ib5 = 180; %  min constant-load exercise
[t,x] = ode15s(@MetabolitesFlux,[0 t_ib5],xo,options,param);
toc

J5 = FluxesFlux(x(end,:),param);
xo = x(end,:);
x5 = x;
t5 = t;
% Required for continuous flux figures.
J5_continuous = zeros(length(t5), 8);
for i = 1:length(t5)
    J5_continuous(i, :) = FluxesFlux(x5(i,:), param);
end

x = [x1' x2' x3' x4' x5']';
t = [t1' (t2+t_ib1)' (t3+t_ib2+t_ib1)' (t4+t_ib3+t_ib2+t_ib1)' (t5+t_ib4+t_ib3+t_ib2+t_ib1)'];

% Required for continuous flux figures.
J_continuous = [J1_continuous' J2_continuous' J3_continuous' J4_continuous' J5_continuous']';

%Defining array for download into Excel

tt1=t';
y=tt1(1:30:end,1);
xlswrite('ExcelProExFlux3minNoCHO.xlsx',y,1,'A3:A604');

variables=x(1:30:end,[3 4 5 6]);  %variables=x(1:200:end,[25 35 36 62 92]); %this is the full list of variables if wanted and expand Column letters accordingly e.g., 'B3:C410' for one additional variable
xlswrite('ExcelProExFlux3minNoCHO.xlsx',variables,1,'B3:E604');

%Plotting
Xatp = param(10);
%% Continuous flux figures.
figure ('NumberTitle','off','Name','Continuous Fluxes') %Fluxes of all 8 pipes

subplot(2,4,1),plot(t,J_continuous(:,8))
ylabel('Jatp (ml H2O/sec)'),xlabel('Time (sec)')
set(gca,'ylim',[0 1250]);
subplot(2,4,2),plot(t,J_continuous(:,1))
ylabel('Jbox (mL H2O/sec)'),xlabel('Time (sec)')
set(gca,'ylim',[0 1210]);
subplot(2,4,3),plot(t,J_continuous(:,2))
ylabel('Jpdh (mL H2O/sec)'),xlabel('Time (sec)')
set(gca,'ylim',[0 1210]);
subplot(2,4,4),plot(t,J_continuous(:,3))
ylabel('Jetc (ml H2O/sec)'),xlabel('Time (sec)')
set(gca,'ylim',[0 1250]);
subplot(2,4,5),plot(t,J_continuous(:,4))
ylabel('Jva (ml H2O/sec)'),xlabel('Time (sec)')
set(gca,'ylim',[0 1250]);
subplot(2,4,6),plot(t,J_continuous(:,7))
ylabel('Jck (ml H2O/sec)'),xlabel('Time (sec)')
set(gca,'ylim',[-1250 1250]);

subplot(2,4,7),plot(t,J_continuous(:,5))
ylabel('Jhl (ml H2O/sec)'),xlabel('Time (sec)')
set(gca,'ylim',[0 10]);
subplot(2,4,8),plot(t,J_continuous(:,6))
ylabel('Jso (ml H2O/sec)'),xlabel('Time (sec)')
set(gca,'ylim',[0 1]);

figure ('NumberTitle','off','Name','Continuous Fluxes') %Fluxes of 4 select pipes

subplot(2,4,1),plot(t,J_continuous(:,8))
ylabel('Jatp (ml H2O/sec)'),xlabel('Time (sec)')
set(gca,'ylim',[0 1250]);
subplot(2,4,2),plot(t,J_continuous(:,1))
ylabel('Jbox (mL H2O/sec)'),xlabel('Time (sec)')
set(gca,'ylim',[0 1210]);
subplot(2,4,3),plot(t,J_continuous(:,2))
ylabel('Jpdh (mL H2O/sec)'),xlabel('Time (sec)')
set(gca,'ylim',[0 1210]);
subplot(2,4,4),plot(t,J_continuous(:,4))
ylabel('Jva (ml H2O/sec)'),xlabel('Time (sec)')
set(gca,'ylim',[0 1250]);


figure ('NumberTitle','off','Name','Tank Water Levels') %Water levels Mito Energy Tanks

subplot(2,4,1),plot(t,x(:,3));
ylabel('NADH (m)'),xlabel('Time (sec)')
set(gca,'xlim',[0 (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],'ylim',[5 8.5]);
subplot(2,4,2),plot(t,x(:,4));
ylabel('PMF (m)'),xlabel('Time (sec)')
set(gca,'xlim',[0 (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],'ylim',[5 8.5]);
subplot(2,4,3),plot(t,x(:,5));
ylabel('ATP (m)'),xlabel('Time (sec)')
set(gca,'xlim',[0 (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],'ylim',[5 8.5]);
subplot(2,4,4),plot(t,x(:,6));
ylabel('PCR (m)'),xlabel('Time (sec)')
set(gca,'xlim',[0 (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],'ylim',[5 8.5]);



figure('NumberTitle','off','Name','CKase & OxPhos flux')
xx=cat(1,0,-diff(x(:,6)));
tt=cat(1,0,diff(t'));
subplot(2,2,1),plot(t,x(:,6))
ylabel('PCR H2O Level (m)'),xlabel('Time (sec)')
set(gca,'xlim',[0 (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],'ylim',[5  8]);
subplot(2,2,2),plot(t,xx./tt*1e6*Xpcr)
ylabel('dPCR/dt (ml H2O/sec)'),xlabel('Time (sec)')
set(gca,'xlim',[0 (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],'ylim',[-1000  1000]);
xx=cat(1,0,-diff(x(:,5)));
tt=cat(1,0,diff(t'));
subplot(2,2,3),plot(t,x(:,5))
ylabel('ATP H2O Level (m)'),xlabel('Time (sec)')
set(gca,'xlim',[0 (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],'ylim',[5  8]);
subplot(2,2,4),plot(t,xx./tt*1e6*Xatp)
ylabel('dATP/dt (ml H2O/sec)'),xlabel('Time (sec)')
set(gca,'xlim',[0 (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],'ylim',[-1000  1000]);

% figure ('NumberTitle','off','Name','Tank Water Levels') %Water levels in each tank
% subplot(2,3,1),plot(t,x(:,1));
% ylabel('Lipid (m)'),xlabel('Time (sec)')
% set(gca,'xlim',[0 (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],'ylim',[5 8.5]);
% subplot(2,3,2),plot(t,x(:,2));
% ylabel('CHO (m)'),xlabel('Time (sec)')
% set(gca,'xlim',[0 (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],'ylim',[5 10.5]);
% subplot(2,3,3),plot(t,x(:,3));
% ylabel('DGRedox (m)'),xlabel('Time (sec)')
% set(gca,'xlim',[0 (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],'ylim',[5 8.5]);
% subplot(2,3,4),plot(t,x(:,4));
% ylabel('DGH (m)'),xlabel('Time (sec)')
% set(gca,'xlim',[0 (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],'ylim',[5 8.5]);
% subplot(2,3,5),plot(t,x(:,5));
% ylabel('DGATP (m)'),xlabel('Time (sec)')
% set(gca,'xlim',[0 (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],'ylim',[5 8.5]);
% subplot(2,3,6),plot(t,x(:,6));
% ylabel('DGPCr (m)'),xlabel('Time (sec)')
% set(gca,'xlim',[0 (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],'ylim',[5 8.5]);


figure ('NumberTitle','off','Name','OxPhos & Power Output') %
% subplot(2,2,1),plot([t_ib1 (t_ib2+t_ib1) (t_ib3+t_ib2+t_ib1) (t_ib4+t_ib3+t_ib2+t_ib1) (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],[J1(3) J2(3) J3(3) J4(3) J5(3)],'ko');
% set(gca,'ylim',[0 1210]);
% ylabel('Jetc (ml H2O/sec)'),xlabel('Time (sec)')
subplot(1,3,2),plot([t_ib1 (t_ib2+t_ib1) (t_ib3+t_ib2+t_ib1) (t_ib4+t_ib3+t_ib2+t_ib1) (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],[J1(4) J2(4) J3(4) J4(4) J5(4)],'ko');
set(gca,'ylim',[0 1250]);
ylabel('Jva (ml H2O/sec)'),xlabel('Time (sec)')
subplot(1,3,1),plot([t_ib1 (t_ib2+t_ib1) (t_ib3+t_ib2+t_ib1) (t_ib4+t_ib3+t_ib2+t_ib1) (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],[J1(8) J2(8) J3(8) J4(8) J5(8)],'ko');
set(gca,'ylim',[0 1250]);
ylabel('Jatp (ml H2O/sec)'),xlabel('Time (sec)');
subplot(1,3,3),plot([t_ib1 (t_ib2+t_ib1) (t_ib3+t_ib2+t_ib1) (t_ib4+t_ib3+t_ib2+t_ib1) (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],[J1(4)/1000000*x(t_ib1, iATP)*9806 J2(4)/1000000*x((t_ib2+t_ib1), iATP)*9806 J3(4)/1000000*x((t_ib3 + t_ib2+t_ib1), iATP)*9806 J4(4)/1000000*x((t_ib4 + t_ib3 + t_ib2+t_ib1), iATP)*9806 J5(4)/1000000*x((t_ib5 + t_ib4 + t_ib3 + t_ib2+t_ib1), iATP)*9806],'ko')
set(gca,'ylim',[0 100]);
ylabel('Po (watts)'),xlabel('Time (Seconds)');
% subplot(2,4,8),plot([t_ib1 (t_ib2+t_ib1) (t_ib3+t_ib2+t_ib1) (t_ib4+t_ib3+t_ib2+t_ib1)],[J1(4)/1000*x(t_ib1, iGh-iGA)*9806 J2(4)/1000*x((t_ib2+t_ib1), iGh-iGA)*9806 J3(4)/1000*x((t_ib3 + t_ib2+t_ib1), iGh-iGA)*9806 J4(4)/1000*x((t_ib4 + t_ib3 + t_ib2+t_ib1), iGh-iGA)*9806],'ko')
% set(gca,'ylim',[0 1200]);
% ylabel('Po (watts)'),xlabel('Time (Seconds)');

figure ('NumberTitle','off','Name','Instantaneous Pipe Flow Rates at End of Period') %
subplot(2,4,1),plot([t_ib1 (t_ib2+t_ib1) (t_ib3+t_ib2+t_ib1) (t_ib4+t_ib3+t_ib2+t_ib1) (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],[J1(8) J2(8) J3(8) J4(8) J5(8)],'ko');
set(gca,'ylim',[0 1200]);
ylabel('Jatp (ml H2O/sec)'),xlabel('Time (sec)');
subplot(2,4,2),plot([t_ib1 (t_ib2+t_ib1) (t_ib3+t_ib2+t_ib1) (t_ib4+t_ib3+t_ib2+t_ib1) (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],[J1(1) J2(1) J3(1) J4(1) J5(1)],'ko');
set(gca,'ylim',[0 1210]);
ylabel('Jbox (mL H2O/sec)'),xlabel('Time (sec)')
subplot(2,4,3),plot([t_ib1 (t_ib2+t_ib1) (t_ib3+t_ib2+t_ib1) (t_ib4+t_ib3+t_ib2+t_ib1) (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],[J1(2) J2(2) J3(2) J4(2) J5(2)],'ko');
set(gca,'ylim',[0 1210]);
ylabel('Jpdh (mL H2O/sec)'),xlabel('Time (sec)')

subplot(2,4,4),plot([t_ib1 (t_ib2+t_ib1) (t_ib3+t_ib2+t_ib1) (t_ib4+t_ib3+t_ib2+t_ib1) (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],[J1(3) J2(3) J3(3) J4(3) J5(3)],'ko');
set(gca,'ylim',[0 1210]);
ylabel('Jetc (ml H2O/sec)'),xlabel('Time (sec)')
subplot(2,4,5),plot([t_ib1 (t_ib2+t_ib1) (t_ib3+t_ib2+t_ib1) (t_ib4+t_ib3+t_ib2+t_ib1) (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],[J1(4) J2(4) J3(4) J4(4) J5(4)],'ko');
set(gca,'ylim',[0 1210]);
ylabel('Jva (ml H2O/sec)'),xlabel('Time (sec)')
subplot(2,4,6),plot([t_ib1 (t_ib2+t_ib1) (t_ib3+t_ib2+t_ib1) (t_ib4+t_ib3+t_ib2+t_ib1) (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],[J1(7) J2(7) J3(7) J4(7) J5(7)],'ko');
set(gca,'ylim',[0 1]);
ylabel('Jck (ml H2O/sec)'),xlabel('Time (sec)')


subplot(2,4,7),plot([t_ib1 (t_ib2+t_ib1) (t_ib3+t_ib2+t_ib1) (t_ib4+t_ib3+t_ib2+t_ib1) (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],[J1(5) J2(5) J3(5) J4(5) J5(5)],'ko');
set(gca,'ylim',[0 10]);
ylabel('Jhl (ml H2O/sec)'),xlabel('Time (sec)')
subplot(2,4,8),plot([t_ib1 (t_ib2+t_ib1) (t_ib3+t_ib2+t_ib1) (t_ib4+t_ib3+t_ib2+t_ib1) (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],[J1(6) J2(6) J3(6) J4(6) J5(6)],'ko');
set(gca,'ylim',[0 0.1]);
ylabel('Jso (ml H2O/sec)'),xlabel('Time (sec)')


% subplot(2,4,8),plot([t_ib1 (t_ib2+t_ib1) (t_ib3+t_ib2+t_ib1) (t_ib4+t_ib3+t_ib2+t_ib1)],[J1(4)/1000*x(t_ib1, iGh-iGA)*9806 J2(4)/1000*x((t_ib2+t_ib1), iGh-iGA)*9806 J3(4)/1000*x((t_ib3 + t_ib2+t_ib1), iGh-iGA)*9806 J4(4)/1000*x((t_ib4 + t_ib3 + t_ib2+t_ib1), iGh-iGA)*9806],'ko')
% set(gca,'ylim',[0 1200]);
% ylabel('Po (watts)'),xlabel('Time (Seconds)');

% subplot(2,4,8),plot([t_ib1 (t_ib2+t_ib1) (t_ib3+t_ib2+t_ib1) (t_ib4+t_ib3+t_ib2+t_ib1)],[J1(Po) J2(Po) J3(Po) J4(Po)],'ko')
% ylabel('Po (watts)'),xlabel('Time (Seconds)');

% BW [7/16/22]
% This code plots ATP utilization as a function of ATP tank level
% In order to do this, a mapping between the timescale of the ode solvers
% (that generate the ATP tank level) and the timescale in which flux rates
% are measured (the discrete timepoints of flux at the end of each
% simulation) needs to be made
% In order to do this, we have to go through the "t" array, which has
% literal time in each entry, until we find the time that matches the time
% at the end of each incubation period
% For example, the end of incubation period 1 (t_ib1) is 600, and the entry
% in the "t" array that is equal to 600 is index 12009
mapped_tib1 = 0;
mapped_tib2 = 0;
mapped_tib3 = 0;
mapped_tib4 = 0;
mapped_tib5 = 0;
for i = 1:length(t)
    if t(i) == t_ib1
        mapped_tib1 = i;
    elseif t(i) == t_ib1+t_ib2
        mapped_tib2 = i;
    elseif t(i) == t_ib1+t_ib2+t_ib3
        mapped_tib3 = i;
    elseif t(i) == t_ib1+t_ib2+t_ib3+t_ib4
        mapped_tib4 = i;
    elseif t(i) == t_ib1+t_ib2+t_ib3+t_ib4+t_ib5
        mapped_tib5 = i;
    end
end

% Plots for DGatp:Jatpase Elasticity
g=9.806/4.184;
figure ('NumberTitle','off','Name','Force-Flow Plots') %
plot( [ g*(x(mapped_tib1, 5)) g*(x(mapped_tib2, 5)) g*(x(mapped_tib3, 5)) g*(x(mapped_tib4, 5)) g*(x(mapped_tib5, 5)) ], [ J1(4) J2(4) J3(4) J4(4) J5(4) ], 'ko')
ylabel('Joxphos (ml H2O/sec)'),xlabel('DGatp (kcal)')
set(gca,'xlim',[12  18],'ylim',[0 1300]);


% Plots for flux vs water level
g=9.806/4.184;
figure ('NumberTitle','off','Name','Force-Flow Plots') %
subplot(1, 3, 1)
plot( [ g*(x(mapped_tib1, 3)-x(mapped_tib1, 4)) g*(x(mapped_tib2, 3)-x(mapped_tib2, 4)) g*(x(mapped_tib3, 3)-x(mapped_tib3, 4)) g*(x(mapped_tib4, 3)-x(mapped_tib4, 4)) g*(x(mapped_tib5, 3)-x(mapped_tib5, 4)) ], [ J1(4) J2(4) J3(4) J4(4) J5(4) ], 'ko')
ylabel('Jetc (ml H2O/sec)'),xlabel('NADH - PMF (kcal)')
set(gca,'xlim',[0 4],'ylim',[0 1300]);

subplot(1, 3, 2)
plot( [ g*(x(mapped_tib1, 4)-x(mapped_tib1, 5)) g*(x(mapped_tib2, 4)-x(mapped_tib2, 5)) g*(x(mapped_tib3, 4)-x(mapped_tib3, 5)) g*(x(mapped_tib4, 4)-x(mapped_tib4, 5)) g*(x(mapped_tib5, 4)-x(mapped_tib5, 5)) ], [ J1(4) J2(4) J3(4) J4(4) J5(4) ], 'ko')
ylabel('Jva (ml H2O/sec)'),xlabel('PMF - ATP (kcal)')
set(gca,'xlim',[0 4],'ylim',[0 1300]);

subplot(1, 3, 3)
plot( [ g*(x(mapped_tib1, 3)-x(mapped_tib1, 5)) g*(x(mapped_tib2, 3)-x(mapped_tib2, 5)) g*(x(mapped_tib3, 3)-x(mapped_tib3, 5)) g*(x(mapped_tib4, 3)-x(mapped_tib4, 5)) g*(x(mapped_tib5, 3)-x(mapped_tib5, 5)) ], [ J1(4) J2(4) J3(4) J4(4) J5(4) ], 'ko')
ylabel('Jva (ml H2O/sec)'),xlabel('NADH - ATP (kcal)')
set(gca,'xlim',[0 5],'ylim',[0 1300]);


figure ('NumberTitle','off','Name','Elasticity Plots') %

subplot(2, 3, 1)
plot( [ x(mapped_tib1, 3) x( mapped_tib2, 3) x( mapped_tib3, 3) x( mapped_tib4, 3) x( mapped_tib5, 3), ], [ J1(4) J2(4) J3(4) J4(4) J5(4) ], 'ko')
ylabel('Jva (ml H2O/sec)'),xlabel('NADH H2O Level (m)')
set(gca,'xlim',[5 8.5],'ylim',[0 1300]);

subplot(2, 3, 2)
% to change tank level argument, change column arg in x() array ie
% x(something, 5) -> x(something, 4)
plot( [ x(mapped_tib1, 4) x( mapped_tib2, 4) x( mapped_tib3, 4) x( mapped_tib4, 4) x( mapped_tib5, 4) ], [ J1(4) J2(4) J3(4) J4(4) J5(4) ], 'ko')
ylabel('Jva (ml H2O/sec)'),xlabel('PMF H2O Level (m)')
set(gca,'xlim',[5 8],'ylim',[0 1300]);

subplot(2, 3, 3)
plot( [ x(mapped_tib1, 5) x( mapped_tib2, 5) x( mapped_tib3, 5) x( mapped_tib4, 5) x( mapped_tib5, 5) ], [ J1(4) J2(4) J3(4) J4(4) J5(4) ], 'ko')
ylabel('Jva (ml H2O/sec)'),xlabel('ATP H2O Level (m)')
set(gca,'xlim',[5 8],'ylim',[0 1300]);

subplot(2, 3, 4)
% Now Proton Leak vs ATP level: to change flux type, change column arg in J() array ie
% J1(10) -> J1(6)
plot( [ x(mapped_tib1, 4) x( mapped_tib2, 4) x( mapped_tib3, 4) x( mapped_tib4, 4) x( mapped_tib5, 4) ], [ J1(5) J2(5) J3(5) J4(5) J5(5) ], 'ko')
ylabel('J_HL (ml H2O/sec)'),xlabel('PMF H2O Level (m)')
subplot(2, 3, 5)
% to change flux type, change column arg in J() array ie
% J1(10) -> J1(6)
plot( [ x(mapped_tib1, 3) x( mapped_tib2, 3) x( mapped_tib3, 3) x( mapped_tib4, 3) x( mapped_tib5, 3) ], [ J1(6) J2(6) J3(6) J4(6) J5(6) ], 'ko')
ylabel('J_SO (ml H2O/sec)'),xlabel('NADH H2O Level (m)')

figure ('NumberTitle','off','Name','Top Down Flux Control Plots') %

subplot(2, 3, 1)
plot( [ x(mapped_tib1, 4) x( mapped_tib2, 4) x( mapped_tib3, 4) x( mapped_tib4, 4) x( mapped_tib5, 4), ], [ J1(3) J2(3) J3(3) J4(3) J5(3) ], 'ko')
ylabel('J_ETC (ml H2O/sec)'),xlabel('PMF H2O Level (m)')
set(gca,'xlim',[5 8.5],'ylim',[0 1300]);

subplot(2, 3, 2)
% to change tank level argument, change column arg in x() array ie
% x(something, 5) -> x(something, 4)
plot( [ x(mapped_tib1, 4) x( mapped_tib2, 4) x( mapped_tib3, 4) x( mapped_tib4, 4) x( mapped_tib5, 4) ], [ J1(4) J2(4) J3(4) J4(4) J5(4) ], 'ko')
ylabel('J_VA (ml H2O/sec)'),xlabel('PMF H2O Level (m)')
set(gca,'xlim',[5 8.5],'ylim',[0 1300]);

subplot(2, 3, 3)
plot( [ x(mapped_tib1, 4) x( mapped_tib2, 4) x( mapped_tib3, 4) x( mapped_tib4, 4) x( mapped_tib5, 4) ], [ J1(5) J2(5) J3(5) J4(5) J5(5) ], 'ko')
ylabel('J_HL (ml H2O/sec)'),xlabel('PMF H2O Level (m)')
set(gca,'xlim',[5 8.5],'ylim',[0 50]);

%%
% dump flow and tank H2O ht values

Jarray = [J1; J2; J3; J4; J5]; % number of incubation periods is number of entries to append
xlswrite('ExcelProExFlux3minNoCHO.xlsx', Jarray, 'Sheet1','L5:S9');

Tankarray = [x1(end,:); x2(end,:); x3(end,:); x4(end,:); x5(end,:); ];
xlswrite('ExcelProExFlux3minNoCHO.xlsx', Tankarray, 'Sheet1','L13:Q17');

