function WAe_ela=Elastic_collision(Ttr,Te,massSp,NumSp)
    kb= 1.380649e-23; % J/K
    sigmaes=zeros(5,1);
    % sigmae,s From 2023 Aiken(D) 
    % N2
    sigmaes(1)=(7.5+5.5e-4*Te-1e-8*Te*Te)*1e-20;
    % N
    sigmaes(2)=(-2.422*power(log(Te),3) + 73.03*power(log(Te),2) - 734*log(Te) + 2466)*1e-20;
    % N2p
    sigmaes(3)=4/3*4.39e-10/Te/Te*log(1.24e7*power(Te,1.5)/sqrt(NumSp(5)));
    % Np
    sigmaes(4)=sigmaes(3);
    grs=0;

    counter=2*massSp(5)./massSp*NumSp(5).*NumSp.*sigmaes*(1+grs);
    if NumSp(5)==0
        counter=0;
    end
    WAe_ela= 3/2*kb*(Te-Ttr)*sqrt(8*kb*Te/pi/massSp(5))*sum(counter);
end