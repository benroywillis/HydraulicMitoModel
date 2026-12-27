%This is the Flux-Based Hydraulic model
%Supplemental Data S8b: progressive exercise with no CHO, but with the PDH
%conductance of each stage of the normal (with CHO) run added to the BOX pipe

clear; close all;
global iFAT iCHO iNADH iPMF iATP iPCR

IndicesFlux();

filename = 'LoadingFlux.xlsx';
[p] = xlsread([filename],'H3:H16');
options = odeset('MaxStep',5e-2);

% Below are the initial water levels
xo(iFAT)  = 8.1;
xo(iCHO)  = 10;
xo(iNADH) = 8;
xo(iPMF)  = 8;
xo(iATP)  = 7.5;
xo(iPCR)  = 7.5;

R = 1; %this denotes resting condition
Ex = 2; %this denotes exercising condition (Ca2+ activation)

t_ib   = 360;                          % 6 min per stage
Ca     = [R    Ex   Ex   Ex   Ex];     % conductance of ETC and VA
demand = [0.03 0.25 0.50 0.75 1.00];   % fraction of vatp
BOXup  = [1.02 1.13 1.30 1.52 1.79];   % factor increase in BOX conductance

t = []; x = []; J_continuous = []; Jarray = []; Tankarray = [];
for stage = 1:5
    param = p;
    param(1) = BOXup(stage)*p(1);
    param(2) = 0; %the PDH pipe is closed
    param(3) = Ca(stage)*p(3);
    param(4) = Ca(stage)*p(4);
    param(12) = demand(stage)*p(12);

    [ts,xs] = ode15s(@MetabolitesFlux,[0 t_ib],xo,options,param);
    Js = zeros(length(ts), 8);
    for i = 1:length(ts)
        Js(i, :) = FluxesFlux(xs(i,:), param);
    end

    xo = xs(end,:);
    t = [t (ts+(stage-1)*t_ib)'];
    x = [x; xs];
    J_continuous = [J_continuous; Js];
    Jarray = [Jarray; Js(end,:)];
    Tankarray = [Tankarray; xo];
end
