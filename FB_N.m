function [Sor_N_FB, Sor_Np_FB, Sor_e_FB, Radi_NpN_FB, QR] = FB_N(Ttr,Tv,Te,                                    ...
                                    E_elc_N,num_Nelc, ...
                                    E_elc_Np,num_Npelc,...
                                    numSp,massSp)

    kb= 1.380649e-23; % J⋅K^−1 = m2*kg/s2/K 
    h=6.62607015e-34; % J⋅Hz^−1
    c=299792458; % m/s
    cmntoJ=1.986e-23; % 1 cm-1

    Radi_NpN_FB=zeros(size(data_BB,1),2);
    Sor_N_FB =zeros(size(E_elc_N,1),1);
    Sor_Np_FB=zeros(size(E_elc_Np,1),1);
    Sor_e_FB=0;

    N2pN_FB=[
               1   0.0102   -0.0032    0.0754   -0.0068   3.1555   0.15;
               2   0.0017    0.5661    0.1008   -0.0121   0.4443   0.10;
               3   0         0.1264    0.0273   -0.0031   0.4570   0.10;
            ];


    for i=1:size(N2p_FB,1)

        kf= Ratecoe(Tc,N2pN_FB(i,2:6));
        change=kf*num_Npelc(1)*numSp(5);
        Sor_N_FB(N2pN_FB(i,1)) =Sor_N_FB(N2pN_FB(i,1))+change;
        Sor_Np_FB(1)           =Sor_Np_FB-change;
        Sor_e_FB               =Sor_e_FB-change;

        Radi_NpN_FB=0;
        QR=QR
        lambij=1/(elc_lad(j,1)-elc_lad(i,1))*1e-2; % m
        gj=elc_lad(j,2); gi=elc_lad(i,2);
        niu0s=sqrt(2*kb*T/massSp);
        k0=lambij*num(i)/8/pi*gj/gi*data_BB(k)/sqrt(pi)/niu0s;
        excape=1.875/k0/Lrad/sqrt(pi*log10(k0*Lrad));

        change=num(j)*data_BB(k)*excape;

        Sor_BB(j)=Sor_BB(j)-change;
        Sor_BB(i)=Sor_BB(i)+change;

        Radi_BB(k,1)=lambij;   %wavelength m
        Radi_BB(k,2)=Radi_BB(k,2)+h*c/lambij; %radiance niu=c/lambda
    end

end