clc; clear all; close all;
global tsim;
ms = 1364.55;
mu1 = 215.84; mu2 = 215.84; mu = 215.84;
Jy = 1809; Jx = 905; Iu = 300; a = 1.20; b = 1.02; dq = 1.14; d = 1.46; V = 10;
kt1 = 142000; kt2 = 142000;
ks =  19750;
kt = 142000;
ks1 = [22250:22250:22250]
ct1 = 0;
ct2 = 0;
for i = 1:length(ks1)
    ks_1 = ks1(i);
    ks = ks_1;
    ct = 0;
    kt = 142000;
    cs = 1239;
    m = [mu Iu ms Jx]; 
    Md = diag(m);
    Cd = [2*(ct + cs) 0 -2*cs 0;
           0  2*(dq*dq*ct + d*d*cs) 0 -2*d*d*cs;
           -2*cs 0 2*cs 0;
           0 -2*d*d*cs 0 2*d*d*cs];
    Kd = [2*(kt + ks) 0 -2*ks 0;
        0 2*(dq*dq*kt + d*d*cs) 0 -2*d*d*ks;
        -2*ks 0 2*ks 0;
        0 -2*d*d*ks 0 2*d*d*ks];
    Ad = [zeros(4) eye(4);-inv(Md)*Kd -inv(Md)*Cd];
    Bd = [zeros(4); inv(Md)];
    Cd = [eye(4) zeros(4); zeros(4) eye(4); -inv(Md)*Kd -inv(Md)*Cd];
    Dd = [zeros(4); zeros(4);inv(Md)];
     tsim = 10;
    my_opt = simset('InitialStep', 0.01, 'OutputVariables', 'txy');
    out = sim('mohinh_ngangdl_1', [0, tsim], my_opt);
    t = out.tout;
    CF_data = out.CF;      
    CF1_data = out.CF1;    
    
    CF_data_values = CF_data.Data;     
    CF1_data_values = CF1_data.Data;   
    t_values = t; 
    
    figure(1); %clf; 
    subplot(221), plot(t_values, CF_data_values, 'k-', 'LineWidth', 0.5); hold on; 
    title('gia toc thang dung Z"s'); 
    ylabel('(Z") [m/s2]'); grid; 
    legend ('(gia toc thang dung Z"s)');

    subplot(222), plot(t_values, CF1_data_values,'k-', 'LineWidth', 0.5); hold on; 
    title('gia toc goc thang dung phi"sx'); 
    ylabel('phi"sy [m/s2]'); grid; 
    legend ('gia toc goc phi"sx');
    
    CF0(i) = std(CF_data); 
    CF(i) = std(CF1_data);   
    ks1(i) = ks(i);
    
    figure(2);
    subplot(121), plot(ks(i), CF0(i), 'ko'); hold on;
    title('Anh huong den gia toc Z"s');
    xlabel('Ks [N/m]');
    ylabel('Z"[m/s^2]');
    grid on;

    subplot(122), plot(ks(i), CF(i), 'ko'); hold on;
    title('Anh huong den gia toc goc phi"sx');
    xlabel('Ks [N/m]');
    ylabel('phi"[m/s^2]');
    grid on;
    
 
variance_CF = var(CF_data);
variance_CF1 = var(CF1_data);


disp(['phuong sai Z"s: ', num2str(variance_CF)]);
disp(['phương sai phi"sy: ', num2str(variance_CF1)]);
end