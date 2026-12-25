function kf=Annaloro14_AtmEIE(Te, ...
                           E_rec,L1,S1,P1, ... % product energy
                           E_pro,L2,S2,P2)
    eVtoJ=1.60217662e-19; % 1 eV
    EH_ion=13.6*eVtoJ;
    NA=6.02214076e23; kb= 1.380649e-23; % J/K
    massSp=[0.0280134; 0.0140067; 0.0280129; 0.0140062; 0.0005486e-3]./NA; %kg/mol
    a=(E_pro-E_rec)/kb/Te;
%     a0=6.17e-12; %m3*s-1*k0.5.
    a0=0.529e-10; % Bohr radius
    alphaA=1; alphaP=0.05; alphaS=0.1; betaA=1;  

    if P1==P2
        kf=sqrt(8*kb*Te/pi/massSp(5))*4*pi*a0^2*a^2*alphaP*(exp(-a)/a-eplson(1,a));

    elseif abs(S1-S2)~=0
        kf=sqrt(8*kb*Te/pi/massSp(5))*4*pi*a0^2*a^2*alphaS*(eplson(2,a)-eplson(4,a));

    else
        kf=sqrt(8*kb*Te/pi/massSp(5))*4*pi*a0^2*a^2*alphaA*power(EH_ion/(E_pro-E_rec),2)*...
            (log(5/4*betaA)*(exp(-a)/a-eplson(1,a))+eplson(1,a)/a-Gf(2,a));
    end
end

function result=eplson(n,a)
    eplsonf=@(y)exp(-a*y)/y^n;
    result=integral(eplsonf,1,inf,'RelTol',1e-5,'AbsTol',1e-5,'ArrayValued',true);
%             E1=@(t)exp(-t)./t;
%         result=integral(E1,rho,inf,'RelTol',1e-5,'AbsTol',1e-5);
end

function result=Gf(n,a)
    Gff=@(y)exp(-a*y)/y*power(log(y),n-1);
    result=integral(Gff,1,inf,'RelTol',1e-5,'AbsTol',1e-5,'ArrayValued',true)/factorial(n-1);
%             E1=@(t)exp(-t)./t;
%         result=integral(E1,rho,inf,'RelTol',1e-5,'AbsTol',1e-5);
end
