function kf_real=N2X_DVe_reallocation(N2_e_DVe,v,T)

    I=1.400892E-39.*1e-7;  % moment of inertia kg*m^2
    h = 6.62607e-34;  % J/HZ
    kb= 1.380649e-23; % J/K
    
    % find rotational quantum numbers and the rates
    [x,kf]=find_rates(N2_e_DVe,v,T);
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

function [x,kf]=find_rates(N2_e_DVe,vib_lad,T)
    Teprows=121; JL0=59; JL50=51; JL100=39; JL150=24;
    Tlist=N2_e_DVe(1:Teprows,3);
    [Trow,frac]=find(T,Tlist);

    row=0;
    for vi=1:vib_lad-1
        row=row+Teprows*(dif(vi,JL0)+dif(vi,JL50)+dif(vi,JL100)+dif(vi,JL150));
    end    

    % for ratres J=0 
    rowJ0=row+Trow;
    kfJ0=N2_e_DVe(rowJ0,4)+(N2_e_DVe(rowJ0+1,4)-N2_e_DVe(rowJ0,4))*frac;

    
    row=row+Teprows;
    if vib_lad>JL50 
        kfJ50=kfJ0;
        x=0;
        kf=kfJ0;
    elseif vib_lad<=JL50
        rowJ50=row+Trow;
        kfJ50=N2_e_DVe(rowJ50,4)+(N2_e_DVe(rowJ50+1,4)-N2_e_DVe(rowJ50,4))*frac;
    end

    % for ratres J=100 
    row=row+Teprows;
    if vib_lad>JL100 && vib_lad<=JL50 % for ratres 51=>J>39 
        x=[0,50];
        kf=[kfJ0,kfJ50];
    elseif vib_lad<=JL100
        rowJ100=row+Trow;
        kfJ100=N2_e_DVe(rowJ100,4)+(N2_e_DVe(rowJ100+1,4)-N2_e_DVe(rowJ100,4))*frac;
    end

    % for ratres J=150 
    row=row+Teprows;
    if vib_lad>JL150 && vib_lad<=JL100 % for ratres 39=>J>24 
        x=[0,50,100];
        kf=[kfJ0,kfJ50,kfJ100];
    elseif vib_lad<=JL150 % for ratres 24=>J 
        rowJ150=row+Trow;
        kfJ150=N2_e_DVe(rowJ150,4)+(N2_e_DVe(rowJ150+1,4)-N2_e_DVe(rowJ150,4))*frac;
        x=[0 50 100 150];
        kf=[kfJ0,kfJ50,kfJ100,kfJ150];
    end

    kf=kf.*1e-6; % cm3/s convert to m3/(s)
%     format='Position: %d';
%     fprintf(format,vib_lad);
end


function length=dif(i,JL)
    if JL-i<0
        length=0;
    else
        length=1;
    end
end

function  [Trow,frac]=find(Ttr,Tlist)
    if Ttr < Tlist(1)
        Trow=1; frac=0;
    else
        for i=1:length(Tlist)
            if Ttr<Tlist(i)
                Trow=i-1;
                break
            end
        end
        frac=(Ttr-Tlist(i-1))/(Tlist(i)-Tlist(i-1));
    end
end
