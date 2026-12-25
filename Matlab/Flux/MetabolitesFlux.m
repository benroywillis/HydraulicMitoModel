function [f] = MetabolitesFlux(t,x,param)

% Rate Equations and Time Derivatives for the hydraulic model.

% Defining Global Variables
global iFAT iCHO iNADH iPMF iATP iPCR

% Defining local variables
FAT   = x(iFAT);
CHO   = x(iCHO);
NADH  = x(iNADH);
PMF   = x(iPMF);
ATP   = x(iATP);
PCR   = x(iPCR);


%Defining parameters (Vmax of DH & proton leak; conductances of DH, ETC, VA; velocity of ATPase)
Cbox   = param(1); %conductance of the Beta oxidation pathway into matrix redox tank
Cpdh   = param(2); %conductance of the glycolytic pathway into matrix redox tank
Cetc   = param(3); %conductance of the ETC (= J/(Gr-Gh))
Cva    = param(4); %conductance of Comp V + ANT (= J/(Gh-GA))
Cpl    = param(5); %conductance of proton leak
Cel    = param(6); %conductance of electron leak (= J/Gr)
Cck    = param(7); %high conductance pipe (CKase) connecting PCr and ATP tanks
ATPmax = param(12); %this is max ATP breakdown rate (1200 mlH2O/sec)
Po     = param(13);
Effcon = param(14);

Pa = 9806; %converts tank H2O height (m) into pressure in Pascals (Pa)

% Computing beta oxidation flux of lipid into matrix redox potential
Cbox = param(1);

J_BOX = Pa*(FAT-NADH)*Cbox;

% Computing PDH flux into NADH tank

Cpdh = param(2); %Conductance of PDH pipe
% PDH pipe kinetic activation factor; 3rd order polynomial
yint = 0.0085;  %Glycolytic activation in absence of changes in Pi, ADP, AMP
p1 = 0.097;   %Glycolytic activation due to Pi
p2 = 0.009;  %Glycolytic activation due to ADP 
p3 = 0.036; %Glycolytic activation due to AMP
DATP = 7.8-ATP; 
Act = yint + p1*DATP + p2*(DATP)^2 + p3*(DATP)^3; %ATP energy activation of glycolysis
J_PDH = Pa*(CHO-NADH)* Cpdh * Act;

% Computing flux of NADH electrons into proton motive force

Cetc = param(3); %Conductance of the ETC pipe

J_ETC = Pa*(NADH-PMF)*Cetc;

% Computing flux of protons into ATP Synthesis & Export

Cva = param(4); % Conductance of the Complex V + ANT pipe
KmADP = 1.5;   %this Km appears to give a K0.5ADP during sims of about 20 uM
nH = 2;
VAkin = (8-ATP)^nH/((8-ATP)^nH+KmADP^nH); %M-M relation with Hill nH and "KmADP"

J_VA = Pa*(PMF-ATP)*Cva*VAkin;
 
% Computing flux of PCr into ATP

Cck = param(7); %Conductance of the CKase pipe

J_CK = Pa*(PCR-ATP)*Cck;

J_ATP = param(12);

% H2O flow out of the ATPase pipe
% DG = 9806 * ATP;
% vmax = param(12); %maximal OxPhos flux with default of 1.2e-3 ^3m H2O/sec
% Po = param(13); % maximal ergometer power output with default value of 28
% Eff = param(14); % contractile efficiencty with default value of 0.449
% 
% v = Po/DG/Eff; 
% if   v <= vmax;
%       J_ATP = Po/DG/Eff;
% else
%       J_ATP = vmax;
% end

% Computing proton leak flux

Cpl = param(5); %Conductance of the proton leak pipe which leaves from the PMF tank

J_HL = Cpl*exp(PMF-6);

% Computing superoxide leak flux
Cel = param(6); %Conductance of the superoxide leak pipe which leaves the ETC pipe

J_SO = Cel*exp(NADH-6);

%Cross-Sect Areas (m^2) of H2O tanks in the control region

Anadh = param(8); %NADH tank area
Apmf  = param(9); %PMF tank area
Aatp  = param(10); %ATP tank area
Apcr  = param(11); %PCR tank area
% Afat  = param(12); %FAT tank area
% Acho  = param(13); %CHO tank area

% Computing Time Derivatives of Global Variables

f(iNADH)    = (J_BOX + J_PDH - J_ETC - J_SO)/Anadh; %
f(iPMF)     = (J_ETC - J_VA - J_HL)/Apmf; %
f(iATP)     = (J_VA + J_CK - J_ATP)/Aatp;
f(iPCR)     = (-J_CK)/Apcr;
f(iFAT)     = 0; % -J_BOX/Afat;
f(iCHO)     = 0; % -J_PDH/Acho;

f = f';


