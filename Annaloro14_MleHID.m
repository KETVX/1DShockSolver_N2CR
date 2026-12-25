% 2014 Annaloro analytical expression for dissociation rates considering 
% vibrational excitation (Pop Eq.5)
function kf=Annaloro14_MleHID(Tv, Ttr, thetav, D0, beta, kdisA)

    kb= 1.380649e-23; % J⋅K^−1 = m2*kg/s2/K
%     eVtoJ=1.60217662e-19; % 1 eV
%     kb_eV=kb/eVtoJ;

                                                %    This term makes the dissociation rate of N2(C3piu) abnormally large,
                                                %  ↓ therefore MMT model is used instead for N2 dissociation
    kf=(1-exp(-thetav/Tv))/(1-exp(-thetav/Ttr))*exp((-D0/kb+beta*Ttr)*(1/Tv-1/Ttr))*kdisA;
    if (-D0/kb+beta*Ttr)>0
        kf=(1-exp(-thetav/Tv))/(1-exp(-thetav/Ttr))*kdisA;
    end
end