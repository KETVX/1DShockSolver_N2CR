function E0h=calc_E0h(DenSp) % J/m3
    nSp=5;
    molwSp=[0.0280134; 0.0140067;  0.0280129; 0.0140062; 0.0005486e-3]; %kg/mol
    h0Sp=[0; 472440; 1509509; 1881903; 0]./molwSp; %J/mol → J/kg, T=298K P=1atm 
    E0h=sum(h0Sp(1:nSp-1).*DenSp(1:nSp-1)); % J/m3
end