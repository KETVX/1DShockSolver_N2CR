function kf=Lemal16_AtmHIE(Ttr, ...
                    mass_rec, mass_col, E_thres) ... % product energy
                     
    % 2016 Lemal analytical expression for rates not included
    % in the papers (Eq.6) 


    kb= 1.380649e-23; % J⋅K^−1 = m2*kg/s2/K
    sigma0=1.21e-23; % 2016 Lemal's cross section m2
    rho=E_thres/kb/Ttr;
    miu=mass_rec*mass_col/(mass_rec+mass_col);

    kf=sqrt(8*kb*Ttr/pi/miu)*sigma0*E1(rho)/rho;

%     format=' %10.4f \n';
%     fprintf(format,rho);    
%     if rho>20
%         a=11;
%     end
end

function result=E1(rho)
%     if rho>=100
%         result=0;
%     else

%         E1=@(t)exp(-t)./t;
%         result=integral(E1,rho,inf,'RelTol',1e-5,'AbsTol',1e-5);
        
        nmax=100;
        n=linspace(1,nmax,nmax);
        y=power(-rho,n)./n./factorial(n);
        gamma=0.57721566490153286060651209008240243104215933593992;
        result=-gamma-log(rho)-sum(y);

%     end
end