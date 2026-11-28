function [eta_SCI_EGN,eta_SCI_GN,G_SCI_EGN,G_SCI_GN] = calculateEGNSCI(P_chn,Phi,Psi,Rs,Kn_EGN)
%CALCULATEEGNSCI Calculate baseline EGN/GN SCI power coefficients and PSD. 

[G_SCI_EGN,G_SCI_GN] = G_SCI_Cal(P_chn,Phi,Psi,Kn_EGN);
P_tot  = 2*P_chn;% total launch power 
eta_SCI_EGN = mean(G_SCI_EGN)*Rs/(P_tot^3);
eta_SCI_GN = mean(G_SCI_GN)*Rs/(P_tot^3);
end
 
function [G_SCI_EGN,G_SCI_GN] = G_SCI_Cal(P_chn,Phi,Psi,Kn_EGN)
 
G_SCI_EGN = 2*(Kn_EGN.K1+Phi.*Kn_EGN.K2+Psi.*Kn_EGN.K3)*P_chn^3;
G_SCI_GN = 2*Kn_EGN.K1*P_chn^3; 
end
