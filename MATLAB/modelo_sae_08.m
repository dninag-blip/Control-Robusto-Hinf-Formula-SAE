
%% MODELO NOMINAL FORMULA SAE ELECTRICO
% Vehiculo de referencia: UPS Racing Team, Ecuador
% Suspension individual delantera
% Referencia: Arevalo et al. (2018)
% Modelo lineal orientado al control H infinito

clear;
clc;
close all;

format short g;

%% 1. PARAMETROS FISICOS PUBLICADOS

ms = 61.10;
mus = 10.90;

Ks = 26220.47;
kt = 102917.70;

MR = 1.3;

g = 9.81;

%% 2. AMORTIGUAMIENTO EQUIVALENTE

% Pendientes de baja velocidad del amortiguador
% Ajustes publicados para la suspension delantera

ccomp = 2354;
cext = 5282;

% Aproximacion viscosa simetrica

cd = (ccomp+cext)/2;

% Parametros equivalentes referidos a la rueda

kw = Ks/MR^2;

cw = cd/MR^2;

% Carga vertical estatica sin aerodinamica

Fz0 = (ms+mus)*g;

%% 3. MOSTRAR PARAMETROS

fprintf('\n========================================\n');
fprintf(' MODELO NOMINAL FORMULA SAE ELECTRICO\n');
fprintf('========================================\n');

fprintf('\nMasa suspendida: %.4f kg\n',ms);
fprintf('Masa no suspendida: %.4f kg\n',mus);

fprintf('Rigidez del resorte: %.4f N/m\n',Ks);
fprintf('Rigidez equivalente: %.4f N/m\n',kw);
fprintf('Rigidez del neumatico: %.4f N/m\n',kt);

fprintf('Relacion de movimiento: %.4f\n',MR);

fprintf('Amortiguamiento del piston: %.4f Ns/m\n',cd);
fprintf('Amortiguamiento equivalente: %.4f Ns/m\n',cw);

fprintf('Carga vertical estatica: %.4f N\n',Fz0);

%% 4. MATRICES DEL MODELO NOMINAL

% Estados:
% x1 = zs - zus
% x2 = dzs
% x3 = zus - zr
% x4 = dzus

a2 = [-kw/ms -cw/ms 0 cw/ms];

a4 = [kw/mus cw/mus -kt/mus -cw/mus];

Ap = [0 1 0 -1; a2; 0 0 0 1; a4];

% Entrada de fuerza ideal

Bv = [0; -1/ms; 0; 1/mus];

% Perturbacion de carretera

Ep = [0; 0; -1; 0];

%% 5. SALIDAS MEDIDAS

% Deformacion y velocidad relativa

Cy = [1 0 0 0; 0 1 0 -1];

%% 6. VARIABLES DE DESEMPENO

% q1 = aceleracion masa suspendida
% q2 = deformacion suspension
% q3 = variacion carga vertical
% q4 = fuerza ideal de control

Cq = [a2; 1 0 0 0; 0 0 -kt 0; 0 0 0 0];

Dqv = [-1/ms; 0; 0; 1];

%% 7. PRESENTACION DE MATRICES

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

%% 8. VERIFICACION DE PROPIEDADES

% Estabilidad nominal

polos = eig(Ap);

estable = all(real(polos)<0);

% Controlabilidad

Mc = ctrb(Ap,Bv);

rangoC = rank(Mc);

controlable = rangoC == size(Ap,1);

% Observabilidad

Mo = obsv(Ap,Cy);

rangoO = rank(Mo);

observable = rangoO == size(Ap,1);

%% 9. RESULTADOS DE VERIFICACION

fprintf('\n========================================\n');
fprintf(' VERIFICACION DEL MODELO NOMINAL\n');
fprintf('========================================\n');

fprintf('\nPOLOS DEL SISTEMA:\n');
disp(polos);

fprintf('Estabilidad nominal: %d\n',estable);

fprintf('Rango controlabilidad: %d\n',rangoC);

fprintf('Rango observabilidad: %d\n',rangoO);

fprintf('Polo dominante: %.8f\n',max(real(polos)));

aprobado = estable && controlable && observable;

if aprobado

    fprintf('\nModelo nominal SAE: APROBADO\n');

else

    error('El modelo nominal requiere revision.');

end

%% 10. GUARDAR MODELO VERIFICADO

save('modelo_sae.mat','ms','mus','Ks','kw','kt','MR','g','ccomp','cext','cd','cw','Fz0','Ap','Bv','Ep','Cy','Cq','Dqv','polos','estable','controlable','observable','aprobado');

fprintf('\nModelo guardado correctamente.\n');

fprintf('Archivo generado: modelo_sae.mat\n');

fprintf('Pendiente: sintesis del controlador H infinito.\n');
