clc; clear all; close all;
global tsim;
tsim = 10;
ms = 1364.55;
mu1 = 215.84; mu2 = 215.84; mu = 215.84;
Jy = 1809; Jx = 905;
ct1 = 0; ct2 = 0; kt1 = 142000; kt2 = 142000;
a = 1.20; b = 1.02; dq = 1.14; d = 1.46; V = 10;
ks11 = 19750; ks21 = 22250; kt11 = 142000; kt12 = 142000; kt13 = 142000; 
kt21 = 142000; kt22 = 142000;  kt23 = 142000; 
cs11 = 1154.3; cs21 = 1239; ct11 = 0; ct21 = 0;
m = [mu1 mu2 ms Jy]; 
Md = diag(m);
 Cd = [(cs11 + ct11) 0 -cs11 a*cs11;
        0  (cs21 + ct21) -cs21 -b*cs21;
        -cs11 -cs21 (cs11 +cs21) (b*cs21 - a*cs11);
         a*cs11 -b*cs21 (b*cs21 - a*cs11) (a*a*cs11 + b*b*cs21)];
    Kd = [(ks11 + kt11) 0 -ks11 a*ks11;
        0 (ks21 + kt21) -ks21 -b*ks21;
        -ks11 -ks21 (ks11 + ks21) (b*ks21 - a*ks11);
        a*ks11 -b*ks21 (b*ks21 - a*ks11) (a*a*ks11 + b*b*ks21)];
    Ad = [zeros(4) eye(4);-inv(Md)*Kd -inv(Md)*Cd];
    Bd = [zeros(4); inv(Md)];
    Cd = [eye(4) zeros(4); zeros(4) eye(4); -inv(Md)*Kd -inv(Md)*Cd];
    Dd = [zeros(4); zeros(4);inv(Md)];
    
   open mohinh_doc
    sim('mohinh_doc')
    
