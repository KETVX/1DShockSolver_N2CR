function kf=Ratecoe(T,A,n,Td,code)

    if code==0  
        kf=A.*power(T/6000,n).*exp(-Td/T);
        
    % Park arrhenius K=A*(T/6000)^n*exp(-B/T) 
    elseif code==1  
        kf=A.*power(T/6000,n).*exp(-Td/T);

    % Arrhenius K=A*T^n*exp(-B/T)
    elseif code==2
        kf=A*power(T,n).*exp(-Td/T);
        %sometimes "exp(-Td/T)" can be extremely small, such that becomes
        %0. Therefore, a small value is asigned.
%         for i=1:size(kf,1)
%             if kf(i)==0
%                 kf(i)=1e-300;
%             end
%         end
    % Room temperature 2024 Aiken
    elseif code==3 
        kf=A*sqrt(T/298);

    % 1958 Flagan K=A*T^n
    elseif code==4
        kf=A*power(T,n);

    % unchanged
    elseif code==5
        kf=A;

    elseif code==6
        t=Td/10000; 
        kf=1e-18*(A(1)/t+A(2)+A(3)*t+A(4)*t*t)*power(t,-3/2)*exp(-A(5)/t);
    end
end