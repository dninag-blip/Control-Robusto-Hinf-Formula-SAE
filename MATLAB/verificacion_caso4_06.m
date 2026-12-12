%% VERIFICACION NUMERICA DEL CASO 4 - INOVE
% Comparacion RK4 y ODE15S
% No modifica los resultados de los codigos anteriores.

clear;
clc;
close all;

%% 1. CARGAR RESULTADOS

M = load('modelo_inove.mat');
S = load('resultados_simulacion_lineal.mat');
R = load('resultados_ajuste_ponderaciones.mat');

P = R.Controladores{4};

Tref = R.ResultadosCaso{4};

Rpas = S.Resultados;

assert(~isempty(P),'No se encontro el controlador del caso 4.');
assert(~isempty(Tref),'No se encontraron los resultados del caso 4.');

frecuencias = S.frecuencias(:);

N = numel(frecuencias);

nk = size(P.Ak,1);

%% 2. CONFIGURACIONES NUMERICAS

dt = S.dt;

dt2 = dt/2;

tolF = R.C.tolF;

op1 = odeset('RelTol',1e-7,'AbsTol',1e-9,'MaxStep',5*dt);

op2 = odeset('RelTol',1e-9,'AbsTol',1e-11,'MaxStep',5*dt2);

%% 3. ALMACENAMIENTO

RMS_RK4 = Tref.RMS_ER;

RMS_ODE1 = zeros(N,1);
RMS_ODE2 = zeros(N,1);

Mejora = zeros(N,1);

Recorrido = zeros(N,1);
RMS_Fz = zeros(N,1);
Fzmin = zeros(N,1);

Error_RK4 = zeros(N,1);
Error_ODE = zeros(N,1);

ErrorPeriodo = zeros(N,1);

EnergiaNE = zeros(N,1);
PotenciaNegativa = zeros(N,1);

Fuera_ER = zeros(N,1);

%% 4. VERIFICACION POR FRECUENCIA

for i = 1:N

    f = frecuencias(i);

    fprintf('\nVerificando caso 4 a %.1f Hz\n',f);

    omega = 2*pi*f;

    X0 = zeros(5+nk,1);

    fun = @(t,X) dinamica_ER(t,X,M,P,S.Ar,omega,tolF);

    %% Primera integracion

    t1 = (0:dt:S.Tf)';

    [ts1,X1] = ode15s(fun,t1,X0,op1);

    assert(numel(ts1)==numel(t1),'Integracion 1 incompleta.');

    assert(all(isfinite(X1(:))),'Estados no finitos.');

    q1 = X1(:,1:4)*M.Cq.' + X1(:,5)*M.Dqv.';

    idx1 = (t1>=S.Tf-10) & (t1<S.Tf);

    RMS_ODE1(i) = sqrt(mean(q1(idx1,1).^2));

    %% Segunda integracion refinada

    t2 = (0:dt2:S.Tf)';

    [ts2,X2] = ode15s(fun,t2,X0,op2);

    assert(numel(ts2)==numel(t2),'Integracion 2 incompleta.');

    assert(all(isfinite(X2(:))),'Estados no finitos.');

    x = X2(:,1:4);

    FER = X2(:,5);

    xK = X2(:,6:end);

    q2 = x*M.Cq.' + FER*M.Dqv.';

    idx2 = (t2>=S.Tf-10) & (t2<S.Tf);

    RMS_ODE2(i) = sqrt(mean(q2(idx2,1).^2));

    %% Comparacion numerica

    Error_RK4(i) = 100*abs(RMS_RK4(i)-RMS_ODE2(i))/max(RMS_ODE2(i),eps);

    Error_ODE(i) = 100*abs(RMS_ODE1(i)-RMS_ODE2(i))/max(RMS_ODE2(i),eps);

    %% Desempeno mecanico

    Mejora(i) = 100*(1-RMS_ODE2(i)/Rpas.RMSa_pasiva(i));

    Recorrido(i) = 1000*max(abs(q2(:,2)));

    RMS_Fz(i) = sqrt(mean(q2(idx2,3).^2));

    Fzmin(i) = min(M.Fz0+q2(:,3));

    %% Comprobacion de periodicidad

    idxAnterior = (t2>=S.Tf-20) & (t2<S.Tf-10);

    diferencia = q2(idx2,1)-q2(idxAnterior,1);

    ErrorPeriodo(i) = 100*sqrt(mean(diferencia.^2))/max(RMS_ODE2(i),eps);

    %% Fuerza solicitada

    y = x*M.Cy.';

    v = xK*P.Ck.'+y*P.Dk.';

    dzdef = x(:,2)-x(:,4);

    rho = tanh(M.k1*x(:,1)+M.c1*dzdef);

    capacidad = M.fc*rho;

    Fmin = min(0,capacidad);

    Fmax = max(0,capacidad);

    fuera = (v<Fmin-tolF) | (v>Fmax+tolF);

    Fuera_ER(i) = 100*mean(fuera(idx2));

    %% Comportamiento energetico

    Fne = M.c0*dzdef+FER;

    Pne = Fne.*dzdef;

    idxE = t2>=S.Tf-10;

    EnergiaNE(i) = trapz(t2(idxE),Pne(idxE));

    PotenciaNegativa(i) = 100*mean(Pne(idx2)<-1e-9);

end

%% 5. TABLA DE RESULTADOS

Resultados = table(frecuencias,RMS_RK4,RMS_ODE1,RMS_ODE2);

Resultados.Properties.VariableNames = {'Frecuencia_Hz','RMS_RK4','RMS_ODE15s','RMS_Refinado'};

Resultados.Mejora_ER_pct = Mejora;

Resultados.Error_RK4_pct = Error_RK4;

Resultados.Error_ODE_pct = Error_ODE;

Resultados.Recorrido_mm = Recorrido;

Resultados.RMS_DeltaFz_N = RMS_Fz;

Resultados.Fzmin_N = Fzmin;

Resultados.ErrorPeriodo_pct = ErrorPeriodo;

Resultados.Fuera_ER_pct = Fuera_ER;

Resultados.EnergiaNoElastica_J = EnergiaNE;

Resultados.PotenciaNegativa_pct = PotenciaNegativa;

fprintf('\n========================================\n');
fprintf(' VERIFICACION NUMERICA DEL CASO 4\n');
fprintf('========================================\n');

disp(Resultados);

%% 6. CRITERIOS DE VERIFICACION

estable = all(real(eig(P.Acl))<0);

convergencia_RK4 = all(Error_RK4<R.C.error_dt_max);

convergencia_ODE = all(Error_ODE<R.C.error_dt_max);

contacto = all(Fzmin>0);

aceleracion = all(Mejora>=-R.C.empeoramiento_max);

recorrido = all(Recorrido./Rpas.Recorrido_pasiva_mm<=R.C.factor_recorrido_max);

carga = all(RMS_Fz./Rpas.RMS_DeltaFz_pasiva_N<=R.C.factor_carga_max);

periodicidad = all(ErrorPeriodo<=R.C.periodicidad_max);

objetivo = mean(Mejora)>=R.C.mejora_media_min;

verificado = estable && convergencia_RK4 && convergencia_ODE;

admisible = verificado && contacto && aceleracion && recorrido && carga && periodicidad;

fprintf('\n========================================\n');
fprintf(' RESULTADO DE LA VERIFICACION\n');
fprintf('========================================\n');

fprintf('Estabilidad lineal: %d\n',estable);

fprintf('Concordancia RK4 y ODE15s: %d\n',convergencia_RK4);

fprintf('Convergencia ODE15s: %d\n',convergencia_ODE);

fprintf('Contacto permanente: %d\n',contacto);

fprintf('Criterio de aceleracion: %d\n',aceleracion);

fprintf('Criterio de recorrido: %d\n',recorrido);

fprintf('Criterio de carga vertical: %d\n',carga);

fprintf('Periodicidad: %d\n',periodicidad);

fprintf('Mejora media ER: %.6f %%\n',mean(Mejora));

fprintf('Error maximo RK4: %.8f %%\n',max(Error_RK4));

fprintf('Error maximo ODE15s: %.8f %%\n',max(Error_ODE));

fprintf('Objetivo del 5 por ciento: %d\n',objetivo);

fprintf('Verificacion numerica: %d\n',verificado);

fprintf('Candidato admisible: %d\n',admisible);

if admisible

    fprintf('\nCASO 4: CANDIDATO VERIFICADO.\n');

    fprintf('Puede continuar a evaluacion de robustez.\n');

else

    fprintf('\nCASO 4: REQUIERE REVISION.\n');

end

%% 7. GUARDAR RESULTADOS

writetable(Resultados,'verificacion_caso4.csv');

save('verificacion_caso4.mat','P','Resultados','verificado','admisible','objetivo');

fprintf('\nVerificacion finalizada.\n');

%% ========================================
% FUNCION DEL MODELO NO LINEAL ER
% ========================================

function dX = dinamica_ER(t,X,M,P,Ar,omega,tolF)

    x = X(1:4);

    FER = X(5);

    xK = X(6:end);

    y = M.Cy*x;

    dxK = P.Ak*xK+P.Bk*y;

    v = P.Ck*xK+P.Dk*y;

    rho = tanh(M.k1*x(1)+M.c1*(x(2)-x(4)));

    capacidad = M.fc*rho;

    Fmin = min(0,capacidad);

    Fmax = max(0,capacidad);

    vlim = min(Fmax,max(Fmin,v));

    if abs(capacidad)>tolF

        u = vlim/capacidad;

    else

        u = 0;

    end

    u = min(1,max(0,u));

    dFER = (-FER+capacidad*u)/M.tau;

    w = Ar*omega*cos(omega*t);

    dx = M.Ap*x+M.Bv*FER+M.Ep*w;

    dX = [dx; dFER; dxK];

end