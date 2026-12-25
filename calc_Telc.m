function [Telc, y_fit]=calc_Telc(Ttr,Tv_N2X,Telc,Te,N2_vib_lad,elc_lad,Num_elc)

%     y_real=log(Num_elc./elc_lad(:,2));
%     y=calc_y(Ttr,Tv_N2X,Telc,Te,N2_vib_lad,elc_lad,Num_elc);
%     fun=sum(abs(y_real-y)./y_real);
%     ynew=y_real;
%     tol=sum(abs(ynew-y)./y);

    kb= 1.380649e-23; % J/K
    eVtoJ=1.60217662e-19; % 1 eV
    y=log(Num_elc./elc_lad(:,2));
    x=elc_lad(:,1)./eVtoJ;

    % only fit with the slope
%     poly_func=@(a) a*(x-x(1))+y(1)-y;
    % anchored at ground state
%     poly_func=@(a) a*(x-x(1))+y(1)-y+calc_b(Ttr,Tv_N2X,-1/a/kb*eVtoJ,Te,N2_vib_lad,elc_lad,Num_elc);
    % fit with the full function
    poly_func=@(a) a*x-y+calc_b2(Ttr,Tv_N2X,-1/a/kb*eVtoJ,Te,N2_vib_lad,elc_lad,Num_elc);

    beta0=-1;
    opt = optimoptions(@lsqnonlin,'Algorithm','trust-region-reflective',...
    'OptimalityTolerance',1e-5,'MaxFunctionEvaluations',100,'Display','off');
    Apara=lsqnonlin(poly_func,beta0,[],[],opt);

    Telc=-1/Apara/kb*eVtoJ;
    Apara=-0.6;
%     y_fit = Apara*(x-x(1))+y(1); 
%     y_fit = Apara*x+calc_b2(Ttr,Tv_N2X,Telc,Te,N2_vib_lad,elc_lad,Num_elc);
%     y_fit = Apara*(x-x(1))+calc_b2(Ttr,Tv_N2X,-1/Apara/kb*eVtoJ,Te,N2_vib_lad,elc_lad,Num_elc);
%     y_fit = Apara*x+calc_b2(Ttr,Tv_N2X,-1/Apara/kb*eVtoJ,Te,N2_vib_lad,elc_lad,Num_elc);
    y_fit =Apara*(x-x(1))+y(1)+calc_b(Ttr,Tv_N2X,-1/Apara/kb*eVtoJ,Te,N2_vib_lad,elc_lad,Num_elc);

%     plot(elc_lad(:,1)./eVtoJ,exp(y_fit),'-','LineWidth',1.5);hold on;
%     plot(elc_lad(:,1)./eVtoJ,Num_elc./elc_lad(:,2) ,'o','LineWidth',1.5);hold on;
%     set(gca, 'YScale', 'log');

%     k=0;
%     while tol>1e-3
%         y=ynew;
%         Tp=1e-5;
%         Telcp=Telc+Tp;
%         yp=calc_y(Ttr,Tv_N2X,Telcp,Te,N2_vib_lad,elc_lad,Num_elc);
%         funp=sum(abs(y_real-yp)./y_real);
%         dedT=(funp-fun)/Tp;
%         Telc=Telc-fun/dedT;
%         ynew=calc_y(Ttr,Tv_N2X,Telc,Te,N2_vib_lad,elc_lad,Num_elc);
%         fun=sum(abs(y_real-ynew)./y_real);
%         k=k+1;    
%         tol=sum(abs(ynew-y)./y);
%     end
%     y=calc_y(Ttr,Tv_N2X,Telc,Te,N2_vib_lad,elc_lad,Num_elc);
end

function y=calc_b(Ttr,Tv_N2X,Texc,Tv_exc,N2_vib_lad,elc_lad,Num_elc)
    kb= 1.380649e-23; % J/K
    h = 6.62607e-34;  % J/HZ
    c = 2.99792458e10; % cm/s
    Be=elc_lad(:,16);
    Qrot=(Ttr./(1.4388.*Be))./2; % 1.4388=h*c/kb (cm)
    eVtoJ=1.60217662e-19; % 1 eV

%     thetav_N2=elc_lad(:,9)*c*h/kb;
%     Qvib_N2=1./(1-exp(-thetav_N2./Tv_exc));
    Qvib=zeros(size(elc_lad,1),1);
    for i=1:size(elc_lad,1)
        vmax=elc_lad(i,7);
        Y=[elc_lad(i,9); elc_lad(i,10); elc_lad(i,11); elc_lad(i,12)];
        Ev=cal_Ev(Y,vmax);
        Qvib(i)=sum(exp(-(Ev-Ev(1))./kb/Tv_exc));
    end

    if size(N2_vib_lad,1)~=1
        Qvib(1)=sum(exp(-(N2_vib_lad(:,1))./kb/Tv_N2X));
    end
    Qelc=elc_lad(:,2).*exp(-elc_lad(:,1)./kb./Texc).*Qvib.*Qrot;

    a=-1/kb/Texc*eVtoJ;
    b=log(sum(Num_elc).*Qvib.*Qrot./sum(Qelc));
    fun=@(x) a.*x+b; 
    x=elc_lad(:,1)./eVtoJ;
    y=fun(x);
    y=y-y(1);
%     b(1)=0;
%     y=b;
    y=b-b(1);
end

function y=calc_b2(Ttr,Tv_N2X,Texc,Tv_exc,N2_vib_lad,elc_lad,Num_elc)
    kb= 1.380649e-23; % J/K
    h = 6.62607e-34;  % J/HZ
    c = 2.99792458e10; % cm/s
    Be=elc_lad(:,16);
    Qrot=(Ttr./(1.4388.*Be))./2; % 1.4388=h*c/kb (cm)
    eVtoJ=1.60217662e-19; % 1 eV

%     thetav_N2=elc_lad(:,9)*c*h/kb;
%     Qvib_N2=1./(1-exp(-thetav_N2./Tv_exc));
    Qvib=zeros(size(elc_lad,1),1);
    for i=1:size(elc_lad,1)
        vmax=elc_lad(i,7);
        Y=[elc_lad(i,9); elc_lad(i,10); elc_lad(i,11); elc_lad(i,12)];
        Ev=cal_Ev(Y,vmax);
        Qvib(i)=sum(exp(-(Ev-Ev(1))./kb/Tv_exc));
    end

    if size(N2_vib_lad,1)~=1
        Qvib(1)=sum(exp(-(N2_vib_lad(:,1))./kb/Tv_N2X));
    end
    Qelc=elc_lad(:,2).*exp(-elc_lad(:,1)./kb./Texc).*Qvib.*Qrot;

    a=-1/kb/Texc*eVtoJ;
    b=log(sum(Num_elc).*Qvib.*Qrot./sum(Qelc));
    fun=@(x) a.*x+b; 
    x=elc_lad(:,1)./eVtoJ;
    y=fun(x);
    y=y-y(1);
    y=b;
end