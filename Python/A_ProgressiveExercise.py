
#Hydraulic model simulator includes 2 fuel sources, 6 tanks (fat, cho, Gr,
#Gh, ATP, PCR)

import Indices
from Fluxes import Fluxes
from Metabolites import Metabolites
import scipy
import matplotlib.pyplot as plt

# Helper function to executing simulations.
def integrate(xo, param, t_start, t_limit):
    # Conversion from https://scipy.github.io/old-wiki/pages/NumPy_for_Matlab_Users.html
    max_step = 5e-2
    # max_step = 1e-4
    ode15s = scipy.integrate.ode(Metabolites).set_integrator('vode', method="bdf", order=3, max_step=max_step, nsteps=1000000)

    x = [xo]
    t = [0]
    odesolver = ode15s.set_initial_value(xo, t_start).set_f_params(param)
    while (odesolver.successful()) and (odesolver.t < t_limit):
        odesolver.integrate(odesolver.t+max_step)
        x.append(odesolver.y.tolist())
        t.append(odesolver.t)
        # print("Last results were "+str(x)+", "+str(t))
        print("Last time step was "+str(t[-1]))
    if not odesolver.successful():
        print("odesolver failed!")
    return t, x

# Load Initial Conditions
xo = [
     8.1, #  iFAT initial tank level.
    10.0, #  iCHO initial tank level.
     8.0, # iNADH initial tank level.
     8.0, #  iPMF initial tank level.
     7.5, #  iATP initial tank level.
     7.5, #  iPCR initial tank level.
]
param = [
     2.50e-8,  # Conductance of beta oxidation pathway.
     1.90e-7,  # ETC conductance.
     1.70e-7,  # ComplexV + ANT conductance.
     2.50e-8,  # ATPase conductance.
     5.00e-9,  # H+ leak conductance.
     2.50e-11, # e- leak conductance.
     1.00e-2,  # CK conductance.
     1.02e+4,  # Fat fuel tank cross-section.
     6.78e-5,  # Redox tank cross-section.
     1.41e-5,  # Dp tank cross-section.
     1.31e-4,  # ATP tank cross-section.
     1.06e-2,  # PCR tank cross-section.
     2.00e-8,  # Glycolytic pathway conductance.
     1.00e-0,  # CHO availability.
     1.22e-3   # Vmax of constant ATP breakdown.
]

# Resting metabolism intubation.
vatp = param[11]
param[11] = 0.03*vatp #resting metabolic rate (fraction of Vmax)
t_ib1 = 1 # resting metabolism
t, x  = integrate(xo, param, 0, t_ib1)
J1    = Fluxes(x[-1], param)
xo    = list(x[-1])
x1    = x
t1    = t

print("Fluxes after initial rest period: "+str(J1))
print("Tank levels after initial rest period: "+str(xo))

# Exercise intubation.
Ex = 2 # This denotes exercising condition (Ca2+ activation)
Cpdh = param[1]
Cetc = param[2]
Cva  = param[3]
Po   = param[12]
param[2] = Ex*Cpdh
param[3] = Ex*Cetc
param[4] = Ex*Cva
param[11] = 1.00*vatp
param[12] = 0.25*Po # 1st exercise intensity

t_ib2 = 1 # 6 min constant-load exercise
t, x  = integrate(xo, param, 0, t_ib2)
J2    = Fluxes(x[-1], param)
xo    = x[-1]
x2    = x
t2    = t

print("Fluxes after first exercise period: "+str(J2))
print("Tank levels after first exercise period: "+str(xo))


# param(13) = .5*Po


# t_ib3 = 360 # 6 min constant-load exercise
# [t,x] = ode15s(@Metabolites,[0 t_ib3],xo,options,param)


# J3 = Fluxes(x(end,:),param)
# xo = x(end,:)
# x3 = x
# t3 = t


# param(13) = .75*Po #3rd ex intensity


# t_ib4 = 360 # 6 min constant-load exercise
# [t,x] = ode15s(@Metabolites,[0 t_ib3],xo,options,param)


# J4 = Fluxes(x(end,:),param)
# xo = x(end,:)
# x4 = x
# t4 = t

# param(13) = 1*Po


# t_ib5 = 360 # 6 min constant-load exercise
# [t,x] = ode15s(@Metabolites,[0 t_ib5],xo,options,param)


# J5 = Fluxes(x(end,:),param)
# xo = x(end,:)
# x5 = x
# t5 = t
print(x1)
x = x1.append(x2)# x3' x4' x5']'
t = t1.append([t+t_ib1 for t in t2])# (t3+t_ib2+t_ib1)' (t4+t_ib3+t_ib2+t_ib1)' (t5+t_ib4+t_ib3+t_ib2+t_ib1)']


# #Defining array for download into Excel

# tt1=t'
# y=tt1(1:30:end,1)
# xlswrite('E_ExcelData.xlsx',y,1,'A3:A1204')

# variables=x(1:30:end,[3 4 5 6])  #variables=x(1:200:end,[25 35 36 62 92]) #this is the full list of variables if wanted and expand Column letters accordingly e.g., 'B3:C410' for one additional variable
# xlswrite('E_ExcelData.xlsx',variables,1,'B3:E1204')

# #Plotting
# Xatp = param(10)
# Xpcr = param(11)
print(t)
print([row[Indices.iATP] for row in x])
fig = plt.figure(figsize=(12,12))
ax0 = fig.add_subplot(2,2,1)
ax0.scatter(t, [row[Indices.iATP] for row in x], color='red', alpha=0.7)
ax0.set_xlabel("Seconds")
ax0.set_ylabel("ATP water tank level [m]")
plt.show()
# figure('NumberTitle','off','Name','CKase & OxPhos flux')
# xx=cat(1,0,-diff(x(:,6)))
# tt=cat(1,0,diff(t'))
# subplot(2,2,1),plot(t,x(:,6))
# ylabel('PCr H2O Level (m)'),xlabel('Time (sec)')
# set(gca,'xlim',[0 (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],'ylim',[5  8])
# subplot(2,2,2),plot(t,xx./tt*1e6*Xpcr)
# ylabel('Net J_CK (ml H2O/sec)'),xlabel('Time (sec)')
# set(gca,'xlim',[0 (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],'ylim',[-1000  1000])
# xx=cat(1,0,-diff(x(:,5)))
# tt=cat(1,0,diff(t'))
# subplot(2,2,3),plot(t,x(:,5))
# ylabel('ATP H2O Level (m)'),xlabel('Time (sec)')
# set(gca,'xlim',[0 (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],'ylim',[5  8])
# subplot(2,2,4),plot(t,xx./tt*1e6*Xatp)
# ylabel('Net J_ATP (ml H2O/sec)'),xlabel('Time (sec)')
# set(gca,'xlim',[0 (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],'ylim',[-1000  1000])


# # figure ('NumberTitle','off','Name','Tank Water Levels') #Water levels in each tank
# # subplot(2,3,1),plot(t,x(:,1))
# # ylabel('Lipid (m)'),xlabel('Time (sec)')
# # set(gca,'xlim',[0 (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],'ylim',[5 8.5])
# # subplot(2,3,2),plot(t,x(:,2))
# # ylabel('CHO (m)'),xlabel('Time (sec)')
# # set(gca,'xlim',[0 (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],'ylim',[5 10.5])
# # subplot(2,3,3),plot(t,x(:,3))
# # ylabel('DGRedox (m)'),xlabel('Time (sec)')
# # set(gca,'xlim',[0 (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],'ylim',[5 8.5])
# # subplot(2,3,4),plot(t,x(:,4))
# # ylabel('DGH (m)'),xlabel('Time (sec)')
# # set(gca,'xlim',[0 (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],'ylim',[5 8.5])
# # subplot(2,3,5),plot(t,x(:,5))
# # ylabel('DGATP (m)'),xlabel('Time (sec)')
# # set(gca,'xlim',[0 (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],'ylim',[5 8.5])
# # subplot(2,3,6),plot(t,x(:,6))
# # ylabel('DGPCr (m)'),xlabel('Time (sec)')
# # set(gca,'xlim',[0 (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],'ylim',[5 8.5])

# figure ('NumberTitle','off','Name','Tank Water Levels') #Water levels Mito Energy Tanks

# subplot(1,4,1),plot(t,x(:,3))
# ylabel('NADH (m)'),xlabel('Time (sec)')
# set(gca,'xlim',[0 (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],'ylim',[5 8.5])
# subplot(1,4,2),plot(t,x(:,4))
# ylabel('PMF (m)'),xlabel('Time (sec)')
# set(gca,'xlim',[0 (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],'ylim',[5 8.5])
# subplot(1,4,3),plot(t,x(:,5))
# ylabel('ATP (m)'),xlabel('Time (sec)')
# set(gca,'xlim',[0 (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],'ylim',[5 8.5])
# subplot(1,4,4),plot(t,x(:,6))
# ylabel('PCR (m)'),xlabel('Time (sec)')
# set(gca,'xlim',[0 (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],'ylim',[5 8.5])


# figure ('NumberTitle','off','Name','OxPhos & Power Output') #
# subplot(2,2,1),plot([t_ib1 (t_ib2+t_ib1) (t_ib3+t_ib2+t_ib1) (t_ib4+t_ib3+t_ib2+t_ib1) (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],[J1(3) J2(3) J3(3) J4(3) J5(3)],'ko')
# set(gca,'ylim',[0 1210])
# ylabel('J_ETC (ml H2O/sec)'),xlabel('Time (sec)')
# subplot(2,2,2),plot([t_ib1 (t_ib2+t_ib1) (t_ib3+t_ib2+t_ib1) (t_ib4+t_ib3+t_ib2+t_ib1) (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],[J1(4) J2(4) J3(4) J4(4) J5(4)],'ko')
# set(gca,'ylim',[0 1200])
# ylabel('J_VA (ml H2O/sec)'),xlabel('Time (sec)')
# subplot(2,2,3),plot([t_ib1 (t_ib2+t_ib1) (t_ib3+t_ib2+t_ib1) (t_ib4+t_ib3+t_ib2+t_ib1) (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],[J1(8) J2(8) J3(8) J4(8) J5(8)],'ko')
# set(gca,'ylim',[0 1200])
# ylabel('J_ATP (ml H2O/sec)'),xlabel('Time (sec)')
# # subplot(2,2,4),plot([t_ib1 (t_ib2+t_ib1) (t_ib3+t_ib2+t_ib1) (t_ib4+t_ib3+t_ib2+t_ib1) (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],[J1(4)/1000*x(t_ib1, iGh-iGA)*9806 J2(4)/1000*x((t_ib2+t_ib1), iGh-iGA)*9806 J3(4)/1000*x((t_ib3 + t_ib2+t_ib1), iGh-iGA)*9806 J4(4)/1000*x((t_ib4 + t_ib3 + t_ib2+t_ib1), iGh-iGA)*9806 J5(4)/1000*x((t_ib5 + t_ib4 + t_ib3 + t_ib2+t_ib1), iGh-iGA)*9806],'ko')
# # set(gca,'ylim',[0 1200])
# # ylabel('Po (watts)'),xlabel('Time (Seconds)')
# # subplot(2,4,8),plot([t_ib1 (t_ib2+t_ib1) (t_ib3+t_ib2+t_ib1) (t_ib4+t_ib3+t_ib2+t_ib1)],[J1(4)/1000*x(t_ib1, iGh-iGA)*9806 J2(4)/1000*x((t_ib2+t_ib1), iGh-iGA)*9806 J3(4)/1000*x((t_ib3 + t_ib2+t_ib1), iGh-iGA)*9806 J4(4)/1000*x((t_ib4 + t_ib3 + t_ib2+t_ib1), iGh-iGA)*9806],'ko')
# # set(gca,'ylim',[0 1200])
# # ylabel('Po (watts)'),xlabel('Time (Seconds)')

# figure ('NumberTitle','off','Name','Instantaneous Pipe Flow Rates at End of Period') #
# subplot(2,4,1),plot([t_ib1 (t_ib2+t_ib1) (t_ib3+t_ib2+t_ib1) (t_ib4+t_ib3+t_ib2+t_ib1) (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],[J1(8) J2(8) J3(8) J4(8) J5(8)],'ko')
# set(gca,'ylim',[0 1200])
# ylabel('J_ATP (ml H2O/sec)'),xlabel('Time (sec)')
# subplot(2,4,2),plot([t_ib1 (t_ib2+t_ib1) (t_ib3+t_ib2+t_ib1) (t_ib4+t_ib3+t_ib2+t_ib1) (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],[J1(1) J2(1) J3(1) J4(1) J5(1)],'ko')
# set(gca,'ylim',[0 1210])
# ylabel('J_BOX (mL H2O/sec)'),xlabel('Time (sec)')
# subplot(2,4,3),plot([t_ib1 (t_ib2+t_ib1) (t_ib3+t_ib2+t_ib1) (t_ib4+t_ib3+t_ib2+t_ib1) (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],[J1(2) J2(2) J3(2) J4(2) J5(2)],'ko')
# set(gca,'ylim',[0 1210])
# ylabel('J_PDH (mL H2O/sec)'),xlabel('Time (sec)')

# subplot(2,4,4),plot([t_ib1 (t_ib2+t_ib1) (t_ib3+t_ib2+t_ib1) (t_ib4+t_ib3+t_ib2+t_ib1) (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],[J1(3) J2(3) J3(3) J4(3) J5(3)],'ko')
# set(gca,'ylim',[0 1210])
# ylabel('J_ETC (ml H2O/sec)'),xlabel('Time (sec)')
# subplot(2,4,5),plot([t_ib1 (t_ib2+t_ib1) (t_ib3+t_ib2+t_ib1) (t_ib4+t_ib3+t_ib2+t_ib1) (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],[J1(4) J2(4) J3(4) J4(4) J5(4)],'ko')
# set(gca,'ylim',[0 1210])
# ylabel('J_VA (ml H2O/sec)'),xlabel('Time (sec)')
# subplot(2,4,6),plot([t_ib1 (t_ib2+t_ib1) (t_ib3+t_ib2+t_ib1) (t_ib4+t_ib3+t_ib2+t_ib1) (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],[J1(7) J2(7) J3(7) J4(7) J5(7)],'ko')
# set(gca,'ylim',[0 1])
# ylabel('J_CK (ml H2O/sec)'),xlabel('Time (sec)')


# subplot(2,4,7),plot([t_ib1 (t_ib2+t_ib1) (t_ib3+t_ib2+t_ib1) (t_ib4+t_ib3+t_ib2+t_ib1) (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],[J1(5) J2(5) J3(5) J4(5) J5(5)],'ko')
# set(gca,'ylim',[0 10])
# ylabel('J_HL (ml H2O/sec)'),xlabel('Time (sec)')
# subplot(2,4,8),plot([t_ib1 (t_ib2+t_ib1) (t_ib3+t_ib2+t_ib1) (t_ib4+t_ib3+t_ib2+t_ib1) (t_ib5+t_ib4+t_ib3+t_ib2+t_ib1)],[J1(6) J2(6) J3(6) J4(6) J5(6)],'ko')
# set(gca,'ylim',[0 0.1])
# ylabel('J_SO (ml H2O/sec)'),xlabel('Time (sec)')


# # subplot(2,4,8),plot([t_ib1 (t_ib2+t_ib1) (t_ib3+t_ib2+t_ib1) (t_ib4+t_ib3+t_ib2+t_ib1)],[J1(4)/1000*x(t_ib1, iGh-iGA)*9806 J2(4)/1000*x((t_ib2+t_ib1), iGh-iGA)*9806 J3(4)/1000*x((t_ib3 + t_ib2+t_ib1), iGh-iGA)*9806 J4(4)/1000*x((t_ib4 + t_ib3 + t_ib2+t_ib1), iGh-iGA)*9806],'ko')
# # set(gca,'ylim',[0 1200])
# # ylabel('Po (watts)'),xlabel('Time (Seconds)')

# # subplot(2,4,8),plot([t_ib1 (t_ib2+t_ib1) (t_ib3+t_ib2+t_ib1) (t_ib4+t_ib3+t_ib2+t_ib1)],[J1(Po) J2(Po) J3(Po) J4(Po)],'ko')
# # ylabel('Po (watts)'),xlabel('Time (Seconds)')

# # BW [7/16/22]
# # This code plots ATP utilization as a function of ATP tank level
# # In order to do this, a mapping between the timescale of the ode solvers
# # (that generate the ATP tank level) and the timescale in which flux rates
# # are measured (the discrete timepoints of flux at the end of each
# # simulation) needs to be made
# # In order to do this, we have to go through the "t" array, which has
# # literal time in each entry, until we find the time that matches the time
# # at the end of each incubation period
# # For example, the end of incubation period 1 (t_ib1) is 600, and the entry
# # in the "t" array that is equal to 600 is index 12009
# mapped_tib1 = 0
# mapped_tib2 = 0
# mapped_tib3 = 0
# mapped_tib4 = 0
# mapped_tib5 = 0
# for i = 1:length(t)
#     if t(i) == t_ib1
#         mapped_tib1 = i
#     elseif t(i) == t_ib1+t_ib2
#         mapped_tib2 = i
#     elseif t(i) == t_ib1+t_ib2+t_ib3
#         mapped_tib3 = i
#     elseif t(i) == t_ib1+t_ib2+t_ib3+t_ib4
#         mapped_tib4 = i
#     elseif t(i) == t_ib1+t_ib2+t_ib3+t_ib4+t_ib5
#         mapped_tib5 = i
#     end
# end

# # Plots for DGatp:Jatpase Elasity
# g=9.806/4.184
# figure ('NumberTitle','off','Name','Force-Flow Plots') #
# plot( [ g*(x(mapped_tib1, 5)) g*(x(mapped_tib2, 5)) g*(x(mapped_tib3, 5)) g*(x(mapped_tib4, 5)) g*(x(mapped_tib5, 5)) ], [ J1(4) J2(4) J3(4) J4(4) J5(4) ], 'ko')
# ylabel('Joxphos (ml H2O/sec)'),xlabel('DGatp (kcal)')
# set(gca,'xlim',[12  18],'ylim',[0 1300])


# # Plots for flux vs water level
# g=9.806/4.184
# figure ('NumberTitle','off','Name','Force-Flow Plots') #
# subplot(1, 3, 1)
# plot( [ g*(x(mapped_tib1, 3)-x(mapped_tib1, 4)) g*(x(mapped_tib2, 3)-x(mapped_tib2, 4)) g*(x(mapped_tib3, 3)-x(mapped_tib3, 4)) g*(x(mapped_tib4, 3)-x(mapped_tib4, 4)) g*(x(mapped_tib5, 3)-x(mapped_tib5, 4)) ], [ J1(4) J2(4) J3(4) J4(4) J5(4) ], 'ko')
# ylabel('J_ETC (ml H2O/sec)'),xlabel('NADH - PMF (kcal)')
# set(gca,'xlim',[0 4],'ylim',[0 1300])

# subplot(1, 3, 2)
# plot( [ g*(x(mapped_tib1, 4)-x(mapped_tib1, 5)) g*(x(mapped_tib2, 4)-x(mapped_tib2, 5)) g*(x(mapped_tib3, 4)-x(mapped_tib3, 5)) g*(x(mapped_tib4, 4)-x(mapped_tib4, 5)) g*(x(mapped_tib5, 4)-x(mapped_tib5, 5)) ], [ J1(4) J2(4) J3(4) J4(4) J5(4) ], 'ko')
# ylabel('J_VA (ml H2O/sec)'),xlabel('PMF - ATP (kcal)')
# set(gca,'xlim',[0 4],'ylim',[0 1300])

# subplot(1, 3, 3)
# plot( [ g*(x(mapped_tib1, 3)-x(mapped_tib1, 5)) g*(x(mapped_tib2, 3)-x(mapped_tib2, 5)) g*(x(mapped_tib3, 3)-x(mapped_tib3, 5)) g*(x(mapped_tib4, 3)-x(mapped_tib4, 5)) g*(x(mapped_tib5, 3)-x(mapped_tib5, 5)) ], [ J1(4) J2(4) J3(4) J4(4) J5(4) ], 'ko')
# ylabel('J_VA (ml H2O/sec)'),xlabel('NADH - ATP (kcal)')
# set(gca,'xlim',[0 5],'ylim',[0 1300])


# figure ('NumberTitle','off','Name','Elasity Plots') #

# subplot(2, 3, 1)
# plot( [ x(mapped_tib1, 3) x( mapped_tib2, 3) x( mapped_tib3, 3) x( mapped_tib4, 3) x( mapped_tib5, 3), ], [ J1(4) J2(4) J3(4) J4(4) J5(4) ], 'ko')
# ylabel('J_VA (ml H2O/sec)'),xlabel('NADH H2O Level (m)')
# set(gca,'xlim',[5 8.5],'ylim',[0 1300])

# subplot(2, 3, 2)
# # to change tank level argument, change column arg in x() array ie
# # x(something, 5) -> x(something, 4)
# plot( [ x(mapped_tib1, 4) x( mapped_tib2, 4) x( mapped_tib3, 4) x( mapped_tib4, 4) x( mapped_tib5, 4) ], [ J1(4) J2(4) J3(4) J4(4) J5(4) ], 'ko')
# ylabel('J_VA (ml H2O/sec)'),xlabel('PMF H2O Level (m)')
# set(gca,'xlim',[5 8],'ylim',[0 1300])

# subplot(2, 3, 3)
# plot( [ x(mapped_tib1, 5) x( mapped_tib2, 5) x( mapped_tib3, 5) x( mapped_tib4, 5) x( mapped_tib5, 5) ], [ J1(4) J2(4) J3(4) J4(4) J5(4) ], 'ko')
# ylabel('J_VA (ml H2O/sec)'),xlabel('ATP H2O Level (m)')
# set(gca,'xlim',[5 8],'ylim',[0 1300])

# subplot(2, 3, 4)
# # Now Proton Leak vs ATP level: to change flux type, change column arg in J() array ie
# # J1(10) -> J1(6)
# plot( [ x(mapped_tib1, 4) x( mapped_tib2, 4) x( mapped_tib3, 4) x( mapped_tib4, 4) x( mapped_tib5, 4) ], [ J1(5) J2(5) J3(5) J4(5) J5(5) ], 'ko')
# ylabel('J_HL (ml H2O/sec)'),xlabel('PMF H2O Level (m)')
# subplot(2, 3, 5)
# # to change flux type, change column arg in J() array ie
# # J1(10) -> J1(6)
# plot( [ x(mapped_tib1, 3) x( mapped_tib2, 3) x( mapped_tib3, 3) x( mapped_tib4, 3) x( mapped_tib5, 3) ], [ J1(6) J2(6) J3(6) J4(6) J5(6) ], 'ko')
# ylabel('J_SO (ml H2O/sec)'),xlabel('NADH H2O Level (m)')

# figure ('NumberTitle','off','Name','Top Down Flux Control Plots') #

# subplot(2, 3, 1)
# plot( [ x(mapped_tib1, 4) x( mapped_tib2, 4) x( mapped_tib3, 4) x( mapped_tib4, 4) x( mapped_tib5, 4), ], [ J1(3) J2(3) J3(3) J4(3) J5(3) ], 'ko')
# ylabel('J_ETC (ml H2O/sec)'),xlabel('PMF H2O Level (m)')
# set(gca,'xlim',[5 8.5],'ylim',[0 1300])

# subplot(2, 3, 2)
# # to change tank level argument, change column arg in x() array ie
# # x(something, 5) -> x(something, 4)
# plot( [ x(mapped_tib1, 4) x( mapped_tib2, 4) x( mapped_tib3, 4) x( mapped_tib4, 4) x( mapped_tib5, 4) ], [ J1(4) J2(4) J3(4) J4(4) J5(4) ], 'ko')
# ylabel('J_VA (ml H2O/sec)'),xlabel('PMF H2O Level (m)')
# set(gca,'xlim',[5 8.5],'ylim',[0 1300])

# subplot(2, 3, 3)
# plot( [ x(mapped_tib1, 4) x( mapped_tib2, 4) x( mapped_tib3, 4) x( mapped_tib4, 4) x( mapped_tib5, 4) ], [ J1(5) J2(5) J3(5) J4(5) J5(5) ], 'ko')
# ylabel('J_HL (ml H2O/sec)'),xlabel('PMF H2O Level (m)')
# set(gca,'xlim',[5 8.5],'ylim',[0 50])

# ##
# # dump flow values
# Jarray = [J1 J2 J3 J4 J5] # number of incubation periods is number of entries to append
# xlswrite('E_ExcelData.xlsx', Jarray, 'Sheet1','L4:S8')
