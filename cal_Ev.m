function Ev=cal_Ev(Y,vmax)
%     Ev=zeros(vmax,1);
%     cmntoJ=1.986e-23; % 1 cm-1
% 
%     for v=1:vmax
%         for i=1:4
%             Ev(v)=Ev(v)+Y(i)*power(v-1+0.5,i);
%         end
%     end
%     Ev=Ev.*cmntoJ;

    % Y: 系数 [Y1 Y2 Y3 Y4]，对应 x^1..x^4，无常数项
    x  = ((1:vmax).' - 0.5);                % 列向量 x = v - 0.5
    c  = 1.986e-23;                         % 1 cm^-1 -> J

    % Horner：(((Y4*x + Y3).*x + Y2).*x + Y1).*x
    Ev = (((Y(4).*x + Y(3)).*x + Y(2)).*x + Y(1)).*x;
    Ev = Ev .* c;
end