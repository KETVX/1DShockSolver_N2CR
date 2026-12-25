function kf=Annaloro14_AtmEII(Te, ...
                              E_rec,E_pro) % product energy
                           
    eVtoJ=1.60217662e-19; % 1 eV
    EH_ion=13.6*eVtoJ;
    NA=6.02214076e23; kb= 1.380649e-23; % J/K
    massSp=[0.0280134; 0.0140067; 0.0280129; 0.0140062; 0.0005486e-3]./NA; %kg/mol
    a=(E_pro-E_rec)/kb/Te;
    a0=0.529e-10; % Bohr radius
    alphaplus=0.67;
    betaplus=1;

    kf=sqrt(8*kb*Te/pi/massSp(5))*4*pi*a0^2*a^2*alphaplus*power(EH_ion/(E_pro-E_rec),2)*...
            (log(5/4*betaplus)*(exp(-a)/a-eplson(1,a))+eplson(1,a)/a-Gf(2,a));
  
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
