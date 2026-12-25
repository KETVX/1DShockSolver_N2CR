% 2014 Annaloro analytical expression for rates not included
% in the papers (Eq.3)
function kf=Annaloro14_MleEID(Te, re, Ed, Edx)

    kb= 1.380649e-23; % J⋅K^−1 = m2*kg/s2/K
%     eVtoJ=1.60217662e-19; % 1 eV
%     kb_eV=kb/eVtoJ;

    A=6.17e-12; % m3*s^-1*K^0.5
%     me=9.10956e-31;
%     sigma=pi*re*re/(eps/Ed);
    a0=0.529e-10;
    kf=A*power(re/a0,2)*Ed/Edx*power(Te,-0.5)*exp(-Ed/kb/Te);

%     kf=1.41e-27*re*re*D0*power(Tee,-0.5)*exp(-D0/kb/Tee);

end