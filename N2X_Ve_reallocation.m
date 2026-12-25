function kf_real=N2X_Ve_reallocation(N2_e_Ve,vi,vj,T)

    I=1.400892E-39.*1e-7;  % moment of inertia kg*m^2
    h = 6.62607e-34;  % J/HZ
    kb= 1.380649e-23; % J/K
    

    % find rotational quantum numbers and the rates
    [x,kf]=find_rates(N2_e_Ve,vi,vj,T);
    logkf=log10(kf);
%     plot(x,logkf); hold on;
    
    % curve fit for the rates
    p=polyfit(x,logkf,length(x)-1);
    Jmax=x(length(x));
    J=linspace(0,Jmax,Jmax+1);
    ykf_log=polyval(p,J);
    
    % calculate the disscociation rate at vib level v using rotational partition function
    Qrot=(2.*J+1).*exp(-h*h/(8*pi*pi*I*kb*T).*J.*(J+1));
    % Qrot_total=(8*pi*pi*I*kb*T)/h/h;
    Qrot_total=sum(Qrot);
    ykf=power(10,ykf_log);
    kf_real=sum(ykf.*Qrot./Qrot_total);
%     if kf(1)<1e-104
%         kf_real=0;
%     end
%     plot(J,ykf_log);

end

function [x,kf]=find_rates(N2_e_Ve,i,j,T)
    Teprows=121; JL0=59; JL50=51; JL100=39; 
    Tlist=N2_e_Ve(1:Teprows,5);
    [Trow,frac]=find(T,Tlist);

    row=0;
    for vi=1:i-1
        row=row+Teprows*(dif(vi,JL0)+dif(vi,JL50)+dif(vi,JL100));
    end    
    
    % for ratres J=0 
    rowJ0=row+dif(i,j-1)*Teprows+Trow;
    kfJ0=N2_e_Ve(rowJ0,6)+(N2_e_Ve(rowJ0+1,6)-N2_e_Ve(rowJ0,6))*frac;
    
    row=row+dif(i,JL0)*Teprows;
    if i>=JL50 || j>=JL50 % for ratres i or j>51
        x=0;
        kf=kfJ0.*1e-6;      
        return;
    else
        rowJ50=row+dif(i,j-1)*Teprows+Trow;
        kfJ50=N2_e_Ve(rowJ50,6)+(N2_e_Ve(rowJ50+1,6)-N2_e_Ve(rowJ50,6))*frac;
    end
    
    row=row+dif(i,JL50)*Teprows;  
    if i>=JL100 || j>=JL100 % for ratres 51=>i or j>39 
        x=[0 50];
        kf=[kfJ0 kfJ50];   
    else % for ratres 39=>i or j
        rowJ100=row+dif(i,j-1)*Teprows+Trow;
        kfJ100=N2_e_Ve(rowJ100,6)+(N2_e_Ve(rowJ100+1,6)-N2_e_Ve(rowJ100,6))*frac;
        x=[0 50 100];
        kf=[kfJ0 kfJ50 kfJ100];   
    end

    kf=kf.*1e-6; % cm3/s convert to m3/(s)

%     finish: kf=kf.*1e-6;
end

function length=dif(i,JL)
    if JL-i<0
        length=0;
    else
        length=JL-i+1;
    end
end

function  [Trow,frac]=find(Ttr,Tlist)
    if Ttr < Tlist(1)
        Trow=1; frac=0;
    else
        for i=1:length(Tlist)
            if Ttr<Tlist(i)
                Trow=i-1;
                break;
            end
        end
        frac=(Ttr-Tlist(i-1))/(Tlist(i)-Tlist(i-1));
    end
end
