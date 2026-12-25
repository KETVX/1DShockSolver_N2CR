function kf=Annaloro14_AtmHIE(Ttr, ...
                    mass_rec, mass_col, E_thres) ... % product energy
                     
    % 2014 Annaloro analytical expression for rates not included
    % in the papers (Eq.8)
    kb= 1.380649e-23; % J⋅K^−1 = m2*kg/s2/K
    sigma0=1e-20; 
    sigma0=1.21e-24; % 2016 Lemal's cross section m2
    xmin=E_thres/kb/Ttr;
    miu=mass_rec*mass_col/(mass_rec+mass_col);
    a1=0.39534; a2=0.3546;
    kf=sqrt(8*kb*Ttr/pi/miu)*sigma0*a1*power(xmin,a2)*exp(-xmin);

end