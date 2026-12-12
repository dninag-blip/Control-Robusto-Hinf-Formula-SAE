
%% MODELO NOMINAL INOVE 1:5
% Proyecto: Control H infinito de suspension vehicular
% Modelo de un cuarto de vehiculo
% Referencia: Pham et al. (2022), Tabla 1 y Tabla 2
% DOI: 10.3311/PPtr.20076

clear;
clc;
close all;

%% 1. PARAMETROS FISICOS

ms  = 2.27;       % kg
mus = 0.25;       % kg

ks  = 1396;       % N/m
kt  = 12270;      % N/m

k0  = 170.4;      % N/m
c0  = 68.83;      % N*s/m

% Parametros del amortiguador ER

k1  = 218.16;     % 1/m
c1  = 21;         % s/m

fc  = 28.07;      % N
tau = 0.043;      % s

umin = 0;
umax = 1;

% Rigidez equivalente

ke = ks + k0;

% Carga vertical estatica

g = 9.81;

Fz0 = (ms + mus)*g;

%% 2. MODELO NOMINAL EN ESPACIO DE ESTADOS

% x1 = zs - zus
% x2 = dzs/dt
% x3 = zus - zr
% x4 = dzus/dt
%
% v = Fuerza ideal de control [N]
% w = dzr/dt [m/s]

Ap = [0          1       0        -1;
     -ke/ms     -c0/ms   0         c0/ms;
      0          0       0         1;
      ke/mus     c0/mus -kt/mus   -c0/mus];

Bv = [0;
     -1/ms;
      0;
      1/mus];

Ep = [0;
      0;
     -1;
      0];

%% 3. SALIDAS MEDIDAS

% y1 = Deformacion de suspension
% y2 = Velocidad relativa

Cy = [1  0  0   0;
      0  1  0  -1];

%% 4. VARIABLES DE DESEMPENO

% q1 = Aceleracion de la carroceria
% q2 = Deformacion de suspension
% q3 = Variacion de carga vertical
% q4 = Fuerza ideal de control

Cq = [-ke/ms  -c0/ms   0    c0/ms;
       1       0      0    0;
       0       0     -kt   0;
       0       0      0    0];

Dqv = [-1/ms;
        0;
        0;
        1];

%% 5. VERIFICACION DE ESTABILIDAD

polos = eig(Ap);

estable = all(real(polos) < 0);

%% 6. VERIFICACION DE CONTROLABILIDAD

Mc = ctrb(Ap,Bv);

rangoC = rank(Mc);

controlable = (rangoC == size(Ap,1));

%% 7. VERIFICACION DE OBSERVABILIDAD

Mo = obsv(Ap,Cy);

rangoO = rank(Mo);

observable = (rangoO == size(Ap,1));

%% 8. PRESENTACION DE RESULTADOS

fprintf('\n');
fprintf('========================================\n');
fprintf(' MODELO NOMINAL INOVE 1:5\n');
fprintf('========================================\n');

fprintf('\nRigidez equivalente: %.4f N/m\n',ke);

fprintf('Carga vertical estatica: %.4f N\n',Fz0);

fprintf('\nMATRIZ Ap:\n');
disp(Ap);

fprintf('\nMATRIZ Bv:\n');
disp(Bv);

fprintf('\nMATRIZ Ep:\n');
disp(Ep);

fprintf('\nMATRIZ Cy:\n');
disp(Cy);

fprintf('\nMATRIZ Cq:\n');
disp(Cq);

fprintf('\nMATRIZ Dqv:\n');
disp(Dqv);

fprintf('\nPOLOS DEL SISTEMA:\n');
disp(polos);

fprintf('Estabilidad nominal: %d\n',estable);

fprintf('Rango controlabilidad: %d\n',rangoC);

fprintf('Rango observabilidad: %d\n',rangoO);

fprintf('\nVERIFICACION:\n');

if estable && controlable && observable

    fprintf('Modelo nominal: APROBADO\n');

else

    fprintf('Modelo nominal: REVISAR\n');

end

%% 9. DIAGRAMA DE POLOS

figure('Color','w');

plot(real(polos),imag(polos),'bx',...
    'MarkerSize',11,'LineWidth',2);

hold on;

xline(0,'k--','LineWidth',1.2);

yline(0,'k:','LineWidth',1);

grid on;
box on;

xlabel('Parte real [s^{-1}]');

ylabel('Parte imaginaria [rad/s]');

title('Polos del modelo nominal INOVE');

xlim([min(real(polos))-30,30]);

ylim(1.2*[-max(abs(imag(polos))),...
           max(abs(imag(polos)))]);

legend('Polos del sistema',...
       'Eje imaginario',...
       'Location','best');

% Exportar figura para el informe

exportgraphics(gcf,...
    'polos_nominal_inove.png',...
    'Resolution',300);

%% 10. GUARDAR MODELO VERIFICADO

assert(estable,...
    'El modelo nominal no es estable.');

assert(controlable,...
    'El modelo nominal no es controlable.');

assert(observable,...
    'El modelo nominal no es observable.');

save('modelo_inove.mat',...
    'ms','mus','ks','kt','k0','c0',...
    'k1','c1','fc','tau','ke','Fz0',...
    'umin','umax','Ap','Bv','Ep',...
    'Cy','Cq','Dqv','polos',...
    'rangoC','rangoO');

fprintf('\nModelo guardado correctamente.\n');
