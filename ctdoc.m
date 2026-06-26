
global tsim;
ms = 1364.55;
mu1 = 215.84; mu2 = 215.84; mu = 215.84;
Jy = 1809; Jx = 905; lu = 300; a = 1.20; b = 1.02; dq = 1.14; d = 1.46; V = 10;


ks = [19750:19750:19750];
CF0 = zeros(1, length(ks));  
CF = zeros(1, length(ks));   

for i = 1:length(ks)
    ks_1 = ks(i);
    ks1 = ks_1;
    ks2 = ks_1 + 2500;
    kt1 = 140000; kt2 = 140000;
    cs1 = 1154.3; cs2 = 1239;
    ct1 = 0; ct2 = 0;

   
    m = [mu1 mu2 ms Jy]; 
    Md = diag(m);
    Cd = [(cs1 + ct1) 0 -cs1 a*cs1;
           0  (cs2 + ct2) -cs2 -b*cs2;
           -cs1 -cs2 (cs1 + cs2) (b*cs2 - a*cs1);
           a*cs1 -b*cs2 (b*cs2 - a*cs1) (a*a*cs1 + b*b*cs2)];
    Kd = [(ks1 + kt1) 0 -ks1 a*ks1;
        0 (ks2 + kt2) -ks2 -b*ks2;
        -ks1 -ks2 (ks1 + ks2) (b*ks2 - a*ks1);
        a*ks1 -b*ks2 (b*ks2 - a*ks1) (a*a*ks1 + b*b*ks2)];
    
  
    Ad = [zeros(4) eye(4); -inv(Md)*Kd -inv(Md)*Cd];
    Bd = [zeros(4); inv(Md)];
    Cd = [eye(4) zeros(4); zeros(4) eye(4); -inv(Md)*Kd -inv(Md)*Cd];
    Dd = [zeros(4); zeros(4); inv(Md)];

    tsim = 10;
    my_opt = simset('InitialStep', 0.01, 'OutputVariables', 'txy');
    out = sim('mohinh_doc_1', [0, tsim], my_opt);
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
    title('gia toc goc thang dung phi"sy'); 
    ylabel('phi"sy [m/s2]'); grid; 
    legend ('gia toc goc phi"sy');
    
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
    title('Anh huong den gia toc goc phi"sy');
    xlabel('Ks [N/m]');
    ylabel('phi"[m/s^2]');
    grid on;
    
 
variance_CF = var(CF_data);
variance_CF1 = var(CF1_data);


disp(['phuong sai Z"s: ', num2str(variance_CF)]);
disp(['phương sai phi"sy: ', num2str(variance_CF1)]);


end
