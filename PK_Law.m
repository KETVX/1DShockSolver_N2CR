function result=PK_Law(niu,Radi_BB,code)

    h=6.62607015e-34; % J⋅Hz^−1
    kb= 1.380649e-23; % J⋅K^−1 = m2*kg/s2/K

    c=299792458; % m/s
%     A=exp(h*niu./kb./Tc)-1;
    A=Radi_BB(5).*Radi_BB(9)./Radi_BB(8)./Radi_BB(6);
    ratio=2*h.*power(niu,3)./c./c./A; % W/(m2*sr*Hz)

    if code==1     % get emission under Boltzmann equilibrium
        result=Radi_BB(3).*ratio;

    elseif code==2 % get absorption under Boltzmann equilibrium
        result=Radi_BB(2)./ratio;
    end
    result=result/c*1e-2; % convert Hz/m to 1/cm/m
end

