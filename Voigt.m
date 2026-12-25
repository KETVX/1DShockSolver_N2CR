function [v,emi_coe,abo_coe]= Voigt(v,Radi_BB,numSp,massSp,Tr,Te,species)
    kb= 1.380649e-23; % J⋅K^−1 = m2*kg/s2/K 
    c=299792458; % m/s
    rSp=[1.9e-10 1.65e-10 1.9e-10 1.65e-10];
    eVtoJ=1.60217662e-19; % 1 eV
    cmntoJ=1.986e-23; % 1 cm-1
    NA=6.02214076e23;
    h0Sp=[0; 472440; 1509509; 1881903;  0]./NA; % T=298K, P=1atm, convert J/mol to J/particle ,

    switch species
        case {'N2'}
            mass=massSp(1);
            r=rSp(1);
            num=numSp(1);
            E_ion=15.581*eVtoJ+h0Sp(1);

        case {'N'}
            mass=massSp(2);
            r=rSp(2);
            num=numSp(2);
            E_ion=14.53414*eVtoJ+h0Sp(2);

        case{'N2p'}
            mass=massSp(3);
            r=rSp(3);
            num=numSp(3);
            E_ion=27.419*eVtoJ+h0Sp(3);

        case{'Np'}
            mass=massSp(4);
            r=rSp(4);
            num=numSp(4);
            E_ion=29.6013*eVtoJ+h0Sp(4);
    end

    v0=Radi_BB(:,1); 
    v0min=floor(min(Radi_BB(:,1)));     v0max=floor(max(Radi_BB(:,1))); 
    v=(v0min-100:1:v0max+100)';

    %%%%%%%%%%%%%%%%%%%%%% Lorentz %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Van der Waals Broadening
    m_avg=sum(numSp.*massSp)/sum(numSp);     
    Vw = zeros(size(Radi_BB,1),1);
    Vw(Vw==0)=20*power((1.6e-33*3^4),0.4)*power(3*kb*Tr/m_avg,0.3)/(c*1e2)*sum(numSp)*1e-6;

    % Pure collisional broadening
    AA=zeros(4,1);
    for i=1:4
        miu=mass*massSp(i)/(mass+massSp(i));
        AA(i)=numSp(i)*pi*power(r+rSp(i),2)*sqrt(8*kb*Tr/pi/miu);
    end
    v_col=sum(AA);
    Vc = zeros(size(Radi_BB,1),1);
    Vc(Vc==0)=2*v_col/c/1e2;

    % Resonance broadening
    geE=Radi_BB(:,5);
    geG=Radi_BB(:,8);
    EinsteinCoefficient=Radi_BB(:,10);
    Vres=1.2893e-019.*(1./v0.^3).*sqrt(geE./geG)...
       .*EinsteinCoefficient.*num;

    % Stark broadening
    E_ion_eu=(E_ion-Radi_BB(:,4))./cmntoJ; %convert to cm-1
    E_ion_eu(E_ion_eu<0)=0;
    E_ion_eu(log10(E_ion_eu)<3.6)=10.^3.6;

    Vs0=1.69e10.*v0.^-2./(E_ion_eu.^2.623).*1e8; % convert cm to Angstrom
    Vs=Vs0*power(Te/1e4,1/3)*numSp(5)/1e22;

    Vs=(1e8./(1e8./v0-Vs./2)-1e8./(1e8./v0+Vs./2)); % convert Angstrom to cm^-1 units
%     Vs = zeros(size(Radi_BB,1),1);
%     Vc(Vc==0)=60;
    %%%%%%%%%%%%%%%%%%%%%%% Gaussian %%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Total pressure broadening (Gaussian)
    Vp=v0.*sqrt(8*log(2)*kb*Tr/mass/c/c);

    % Apparatus function
    AF=0; %unit in Angstrom
    Va=(1e8./(1e8./v0-AF./2)-1e8./(1e8./v0+AF./2)); % convert Angstrom to cm^-1 units

    %%%%%%%%%%%%%%%% Total boardening %%%%%%%%%%%%%%%%%%%%%
    v0=v0';
    VL=(Vw+Vc+Vres+Vs)';
    VD=(Vp+Va)';

    %利用两个线型半高宽得到复数z，代入fadf函数计算得到voigt线型
    %gamma=VD/2 sigma=VD/(2*sqrt*(2*ln2))
    aD=(ones(length(v),1)*VD);    
    vv0=v*ones(1,length(v0))-ones(length(v),1)*v0;
    x=vv0.*(sqrt(log(2)))./(aD./2);              %x=(v-v0)/(sqrt(2)*sigma)
    y=ones(length(v),1)*(VL./VD)*(sqrt(log(2))); %y=gamma/(sqrt(2)*sigma)
    z=x+1i*y;
    w = fadf(z);
    gv=real(w).*sqrt(log(2))./(VD*sqrt(pi)./2);

    % apply lineshape
    emi_coe=gv*Radi_BB(:,2);
    abo_coe=gv*Radi_BB(:,3);
    plot(v,emi_coe);% wavenumber
    xlabel('Wavenumber (cm^{-1})');  ylabel('Emission coefficient'); 


end