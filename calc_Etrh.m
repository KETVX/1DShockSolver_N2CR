function Etrh=calc_Etrh(DenSp,T) % J/m3
    NA=6.02214076e23; kb= 1.380649e-23; Runi=NA*kb; % J/mol/K nSp=5;
    molwSp=[0.0280134; 0.0140067;  0.0280129; 0.0140062; 0.0005486e-3]; %kg/mol
    freSp=[5/2; 3/2; 5/2; 3/2; 3/2]; 
    RSp=Runi./molwSp; %J/(K*kg)
    nSp=5;
    
    Etrh=sum((freSp(1:nSp-1)).*RSp(1:nSp-1).*T.*DenSp(1:nSp-1)); % J/m3
end