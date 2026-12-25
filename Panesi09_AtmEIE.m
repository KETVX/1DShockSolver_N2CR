function kf=Panesi09_AtmEIE(Te, ...
                    E_rec,A1,S1, ... % product energy
                    E_pro,A2,S2)
    eVtoJ=1.60217662e-19; % 1 eV
    kb= 1.380649e-23; % J/K
    kb_eV=kb/eVtoJ;
    NA=6.02214076e23; kb= 1.380649e-23; % J/K
    Runi=NA*kb; % J/mol/K
    molwSp=[0.0280134; 0.0140067; 0.0280129; 0.0140062; 0.0005486e-3]; %kg/mol

    EH=13.6;
    a=(E_pro-E_rec)/kb/Te;
    a0=0.529e-10;
    if S1==-1
        alpha=1;
    else
        alpha=0.05;
    end
    niue=power(8*Runi*Te/pi/molwSp(5),0.5);
    I1a=0.63255*power(a,-1.6454)*exp(-a);
    % selection rule
    if abs(A1-A2)==1 && S1==S2 % optical allowed
        if A1==0 && A2==0
            I2a=0.23933*power(a,-1.4933)*exp(-a);
            kf=4*pi*niue*a0*a0*alpha*a*a*I2a; % m3/s
        else
            kf=4*pi*niue*a0*a0*alpha*power(EH/kb_eV/Te,2)*I1a; % m3/s
        end
        
    else % optical forbidden
        I2a=0.23933*power(a,-1.4933)*exp(-a);
        kf=4*pi*niue*a0*a0*alpha*a*a*I2a; % m3/s
    end

end