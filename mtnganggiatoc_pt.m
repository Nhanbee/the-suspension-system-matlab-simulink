clc; clear all; close all;
global tsim;
tsim = 10;
ms = 1364.55;
mu = 215.84;
Jx = 905;
Iu = 300;
ct1 = 0; 
kt1 = 142000; 
dq = 1.14; 
d = 1.46; 
ks1 = 22250; 
cs1 = 1239;
%% TH1 ks=ks1;kt=kt1;cs=cs1;ct=ct1
m = [mu Iu ms Jx]; 
Mn = diag(m);
 Cn1 = [2*(ct1 + cs1)           0           -2*cs1     0;
              0     2*(dq*dq*ct1+d*d*cs1)     0    -2*d*d*cs1;
             -2*cs1             0            2*cs1      0 ;
              0             -2*d*d*cs1          0     2*d*d*cs1];
     
    Kn1 = [2*(kt1 + ks1)            0             -2*ks1      0;
                0       2*(dq*dq*kt1+d*d*ks1)     0   -2*d*d*ks1;
            -2*ks1                  0             2*ks1     0;
                0               -2*d*d*ks1          0   2*d*d*ks1];
       
    An1 = [zeros(4) eye(4);-inv(Mn)*Kn1 -inv(Mn)*Cn1];
    Bn1 = [zeros(4); inv(Mn)];
    Cn1 = [eye(4) zeros(4); zeros(4) eye(4); -inv(Mn)*Kn1 -inv(Mn)*Cn1];
    Dn1 = [zeros(4); zeros(4);inv(Mn)];
    
   open mohinh_ngang
   sim('mohinh_ngang')