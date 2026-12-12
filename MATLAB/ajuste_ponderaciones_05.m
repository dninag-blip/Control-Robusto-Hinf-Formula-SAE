%% AJUSTE DE PONDERACIONES H INFINITO - INOVE 1:5
% Proyecto: Control H infinito de suspension vehicular
% Evaluacion del desempeno semiactivo del amortiguador ER
% El controlador inicial no se sobrescribe.

clear;
clc;
close all;

%% 1. CARGAR MODELO Y RESULTADOS ANTERIORES

M = load('modelo_inove.mat');
K0 = load('controlador_hinf.mat');
S = load('resultados_simulacion_lineal.mat');
R0 = load('resultados_validacion_er.mat');

Rpas = S.Resultados;
Rer0 = R0.Resultados_ER;

assert(isequal(S.frecuencias(:),Rpas.Frecuencia_Hz(:)),'Frecuencias lineales inconsistentes.');
assert(isequal(S.frecuencias(:),Rer0.Frecuencia_Hz(:)),'Frecuencias ER inconsistentes.');

%% 2. PONDERACIONES INICIALES

Wbase = diag(K0.W).';
w_ref = K0.w_ref;

fprintf('\n========================================\n');
fprintf(' AJUSTE DE PONDERACIONES - INOVE 1:5\n');
fprintf('========================================\n');

fprintf('\nPONDERACIONES INICIALES:\n');
fprintf('Wa = %.8f\n',Wbase(1));
fprintf('Ws = %.8f\n',Wbase(2));
fprintf('Wt = %.8f\n',Wbase(3));
fprintf('Wv = %.8f\n',Wbase(4));

%% 3. COMBINACIONES DE PONDERACIONES

% Columnas:
% alpha_a, alpha_s, alpha_t, alpha_v
% Caso 1: controlador inicial.

Alpha = [
    1.0   1.0   1.0   1.0;
    1.0   1.0   1.0   3.0;
    1.0   1.0   1.0   6.0;
    1.0   1.0   1.0  10.0;
    1.0   2.0   1.0   1.0;
    1.0   4.0   1.0   1.0;
    1.0   2.0   1.0   3.0;
    1.0   4.0   1.0   3.0;
    1.0   2.0   1.0   6.0;
    1.0   4.0   1.0   6.0;
    0.5   2.0   1.0   3.0;
    2.0   0.5   1.0   3.0;
    2.0   4.0   1.0   6.0;
    1.0   2.0   2.0   3.0;
    1.0   4.0   2.0   6.0;
    1.0   4.0   0.5   6.0
];

Ncasos = size(Alpha,1);
Pesos = Alpha.*Wbase;

%% 4. CRITERIOS PROVISIONALES DE DISENO

% Mejora media minima de aceleracion RMS

C.mejora_media_min = 5;

% Empeoramiento individual tolerado en porcentaje

C.empeoramiento_max = 0.1;

% Recorrido maximo relativo al pasivo

C.factor_recorrido_max = 1.10;

% Variacion RMS de carga relativa al pasivo

C.factor_carga_max = 1.05;

% Diferencia entre ventanas consecutivas

C.periodicidad_max = 0.5;

% Error maximo al reducir el paso temporal

C.error_dt_max = 0.1;

% Tolerancia numerica de fuerza [N]

C.tolF = 1e-6;

%% 5. ALMACENAMIENTO DE RESULTADOS

GammaPropia = nan(Ncasos,1);
GammaComun = nan(Ncasos,1);
Orden = nan(Ncasos,1);
PoloDom = nan(Ncasos,1);

MejoraMedia = nan(Ncasos,1);
MejoraMin = nan(Ncasos,1);
FueraMedia = nan(Ncasos,1);
ErrorFuerzaMedio = nan(Ncasos,1);

FzMin = nan(Ncasos,1);
RecFactorMax = nan(Ncasos,1);
CargaFactorMax = nan(Ncasos,1);
PeriodoErrorMax = nan(Ncasos,1);

Estable = false(Ncasos,1);
Admisible = false(Ncasos,1);
Objetivo = false(Ncasos,1);

Estado = strings(Ncasos,1);

Controladores = cell(Ncasos,1);
ResultadosCaso = cell(Ncasos,1);

Detalle = table();

%% 6. EVALUACION DE LOS 16 CASOS

for i = 1:Ncasos

    fprintf('\n----------------------------------------\n');
    fprintf('CASO %d DE %d\n',i,Ncasos);
    fprintf('----------------------------------------\n');

    fprintf('Wa = %.8f\n',Pesos(i,1));
    fprintf('Ws = %.8f\n',Pesos(i,2));
    fprintf('Wt = %.8f\n',Pesos(i,3));
    fprintf('Wv = %.8f\n',Pesos(i,4));

    try

        %% 6.1 MATRICES PONDERADAS

        W = diag(Pesos(i,:));

        Cz = W*M.Cq;
        Dzv = W*M.Dqv;

        Bp = [M.Ep*w_ref M.Bv];
        Cp = [Cz; M.Cy];

        Dp = [zeros(4,1) Dzv; zeros(2,1) zeros(2,1)];

        Pd = ss(M.Ap,Bp,Cp,Dp);

        %% 6.2 SINTESIS H INFINITO

        if i == 1

            % Reutilizar el controlador inicial

            K = K0.K;

        else

            [K,~,gamma] = hinfsyn(Pd,2,1);

            if isempty(K) || ~isfinite(gamma)
                error('Sintesis H infinito no valida.');
            end

        end

        [Ak,Bk,Ck,Dk] = ssdata(K);

        nk = size(Ak,1);

        Orden(i) = nk;

        %% 6.3 SISTEMA LINEAL EN LAZO CERRADO

        A11 = M.Ap+M.Bv*Dk*M.Cy;
        A12 = M.Bv*Ck;
        A21 = Bk*M.Cy;
        A22 = Ak;

        Acl = [A11 A12; A21 A22];

        Bcl = [M.Ep*w_ref; zeros(nk,1)];

        C11 = M.Cq+M.Dqv*Dk*M.Cy;
        C12 = M.Dqv*Ck;

        Ccl_fisico = [C11 C12];

        polos = eig(Acl);

        PoloDom(i) = max(real(polos));

        Estable(i) = all(real(polos)<0);

        if ~Estable(i)

            Estado(i) = "INESTABLE";

            fprintf('Caso descartado por inestabilidad.\n');

            if i == 1
                error('El controlador inicial no es estable.');
            end

            continue;

        end

        %% 6.4 NORMA H INFINITO PROPIA

        Tpropia = ss(Acl,Bcl,W*Ccl_fisico,zeros(4,1));

        GammaPropia(i) = hinfnorm(Tpropia,1e-6);

        %% 6.5 NORMA H INFINITO COMUN

        % Todos los casos se evaluan con los pesos iniciales.

        Tcomun = ss(Acl,Bcl,K0.W*Ccl_fisico,zeros(4,1));

        GammaComun(i) = hinfnorm(Tcomun,1e-6);

        assert(isfinite(GammaPropia(i)),'Norma propia no finita.');
        assert(isfinite(GammaComun(i)),'Norma comun no finita.');

        %% 6.6 GUARDAR CONTROLADOR DEL CASO

        P = struct();

        P.Ak = Ak;
        P.Bk = Bk;
        P.Ck = Ck;
        P.Dk = Dk;

        P.Acl = Acl;
        P.K = K;
        P.W = W;

        P.Caso = i;
        P.GammaPropia = GammaPropia(i);
        P.GammaComun = GammaComun(i);

        Controladores{i} = P;

        %% 6.7 SIMULACION NO LINEAL ER

        T = evaluar_ER(M,P,S,Rpas,S.dt,C.tolF);

        T.Caso = repmat(i,height(T),1);

        T = movevars(T,'Caso','Before',1);

        %% 6.8 VERIFICAR REPRODUCIBILIDAD

        if i == 1

            diferencia = abs(T.RMS_ER-Rer0.RMS_ER);
            referencia = max(abs(Rer0.RMS_ER),eps);

            error_base = 100*max(diferencia./referencia);

            fprintf('\nDiferencia respecto al codigo 4: %.8f %%\n',error_base);

            assert(error_base<0.1,'El caso inicial no reproduce los resultados del codigo 4.');

        end

        %% 6.9 INDICADORES GENERALES

        MejoraMedia(i) = mean(T.Mejora_pct);

        MejoraMin(i) = min(T.Mejora_pct);

        FueraMedia(i) = mean(T.Fuera_ER_pct);

        ErrorFuerzaMedio(i) = mean(T.ErrorFuerza_RMS_N);

        FzMin(i) = min(T.Fzmin_N);

        RecFactorMax(i) = max(T.FactorRecorrido);

        CargaFactorMax(i) = max(T.FactorCarga);

        PeriodoErrorMax(i) = max(T.ErrorPeriodo_pct);

        %% 6.10 CRITERIOS DE ACEPTACION

        [Admisible(i),Objetivo(i)] = verificar_criterios(T,C);

        if Objetivo(i)

            Estado(i) = "CANDIDATO";

        elseif Admisible(i)

            Estado(i) = "ADMISIBLE";

        else

            Estado(i) = "NO ADMISIBLE";

        end

        %% 6.11 MOSTRAR RESULTADOS

        fprintf('\nGamma propia: %.6f\n',GammaPropia(i));
        fprintf('Gamma comun: %.6f\n',GammaComun(i));
        fprintf('Orden controlador: %d\n',Orden(i));
        fprintf('Polo dominante: %.6f\n',PoloDom(i));

        fprintf('Mejora media ER: %.4f %%\n',MejoraMedia(i));
        fprintf('Peor mejora ER: %.4f %%\n',MejoraMin(i));
        fprintf('Fuera intervalo ER: %.4f %%\n',FueraMedia(i));

        fprintf('Carga vertical minima: %.4f N\n',FzMin(i));
        fprintf('Factor maximo recorrido: %.6f\n',RecFactorMax(i));
        fprintf('Factor maximo carga RMS: %.6f\n',CargaFactorMax(i));

        fprintf('Estado: %s\n',char(Estado(i)));

        ResultadosCaso{i} = T;

        if isempty(Detalle)

            Detalle = T;

        else

            Detalle = [Detalle; T];

        end

    catch ME

        Estado(i) = "ERROR NUMERICO";

        Admisible(i) = false;
        Objetivo(i) = false;

        fprintf('\nERROR EN EL CASO %d:\n',i);
        fprintf('%s\n',ME.message);

        if i == 1

            rethrow(ME);

        end

    end

end

%% 7. TABLA GENERAL

Resumen = table((1:Ncasos)',Pesos(:,1),Pesos(:,2),Pesos(:,3),Pesos(:,4));

Resumen.Properties.VariableNames = {'Caso','Wa','Ws','Wt','Wv'};

Resumen.GammaPropia = GammaPropia;
Resumen.GammaComun = GammaComun;

Resumen.OrdenK = Orden;
Resumen.PoloDominante = PoloDom;

Resumen.MejoraMedia_ER_pct = MejoraMedia;
Resumen.MejoraMin_ER_pct = MejoraMin;

Resumen.FueraIntervalo_pct = FueraMedia;
Resumen.ErrorFuerzaMedio_N = ErrorFuerzaMedio;

Resumen.Fzmin_N = FzMin;

Resumen.FactorRecorridoMax = RecFactorMax;
Resumen.FactorCargaMax = CargaFactorMax;
Resumen.ErrorPeriodoMax_pct = PeriodoErrorMax;

Resumen.Estable = Estable;
Resumen.Admisible = Admisible;
Resumen.Objetivo = Objetivo;
Resumen.Estado = Estado;

fprintf('\n========================================\n');
fprintf(' RESUMEN GENERAL DE PONDERACIONES\n');
fprintf('========================================\n');

columnas = {'Caso','Wa','Ws','Wt','Wv','GammaComun','MejoraMedia_ER_pct','MejoraMin_ER_pct','FueraIntervalo_pct','Fzmin_N','Admisible','Objetivo','Estado'};

disp(Resumen(:,columnas));

%% 8. IDENTIFICAR EL MEJOR CASO EXPLORATORIO

validos = find(Admisible & isfinite(MejoraMedia));

MejorExploratorio = [];

mejor = NaN;

if ~isempty(validos)

    % Ordenar por mayor mejora media.
    % En caso de empate, utilizar la peor frecuencia.

    criterios = [-MejoraMedia(validos) -MejoraMin(validos)];

    [~,orden] = sortrows(criterios,[1 2]);

    validos = validos(orden);

    mejor = validos(1);

    MejorExploratorio = Controladores{mejor};

    fprintf('\n========================================\n');
    fprintf(' MEJOR CASO EXPLORATORIO ADMISIBLE\n');
    fprintf('========================================\n');

    fprintf('Caso: %d\n',mejor);
    fprintf('Mejora media ER: %.6f %%\n',MejoraMedia(mejor));

    disp(ResultadosCaso{mejor});

else

    fprintf('\nNo se obtuvo un caso admisible.\n');

end

%% 9. VERIFICACION CON MENOR PASO TEMPORAL

candidatos = validos(Objetivo(validos));

Candidato = [];

CasoSeleccionado = NaN;

Refinamiento = table();

for j = 1:numel(candidatos)

    i = candidatos(j);

    fprintf('\nVerificando caso %d con dt/2\n',i);

    P = Controladores{i};

    T1 = ResultadosCaso{i};

    try

        T2 = evaluar_ER(M,P,S,Rpas,S.dt/2,C.tolF);

        diferencia = abs(T2.RMS_ER-T1.RMS_ER);

        referencia = max(abs(T2.RMS_ER),eps);

        Error_dt = 100*diferencia./referencia;

        error_maximo = max(Error_dt);

        [~,objetivo_refinado] = verificar_criterios(T2,C);

        aprobado = objetivo_refinado && error_maximo<C.error_dt_max;

        mejora_refinada = mean(T2.Mejora_pct);

        fila = table(i,error_maximo,mejora_refinada,aprobado);

        fila.Properties.VariableNames = {'Caso','ErrorMax_dt_pct','MejoraMediaRefinada_pct','Aprobado'};

        if isempty(Refinamiento)

            Refinamiento = fila;

        else

            Refinamiento = [Refinamiento; fila];

        end

        fprintf('Error maximo dt: %.8f %%\n',error_maximo);

        if aprobado

            Candidato = P;

            Candidato.Resultados = T2;

            Candidato.Error_dt_pct = Error_dt;

            CasoSeleccionado = i;

            fprintf('Caso %d APROBADO.\n',i);

            break;

        else

            fprintf('Caso %d NO APROBADO.\n',i);

        end

    catch ME

        fprintf('Error durante el refinamiento:\n');
        fprintf('%s\n',ME.message);

    end

end

%% 10. RESULTADO DE LA SELECCION

fprintf('\n========================================\n');
fprintf(' RESULTADO DE LA SELECCION\n');
fprintf('========================================\n');

if ~isempty(Candidato)

    fprintf('Caso seleccionado: %d\n',CasoSeleccionado);

    fprintf('\nPonderaciones seleccionadas:\n');

    disp(diag(Candidato.W).');

    mejora_final = mean(Candidato.Resultados.Mejora_pct);

    fprintf('Mejora media refinada: %.6f %%\n',mejora_final);

    fprintf('Gamma propia: %.6f\n',Candidato.GammaPropia);

    fprintf('Gamma comun: %.6f\n',Candidato.GammaComun);

    fprintf('Polo dominante: %.6f\n',max(real(eig(Candidato.Acl))));

    fprintf('\nRESULTADOS DEL CANDIDATO:\n');

    disp(Candidato.Resultados);

    fprintf('\nERROR AL REDUCIR EL PASO:\n');

    disp(Candidato.Error_dt_pct);

    fprintf('\nPendiente: evaluacion de robustez parametrica.\n');

else

    fprintf('Ningun caso supero todos los criterios.\n');

    fprintf('No se establece un controlador definitivo.\n');

    fprintf('Revisar ponderaciones o estrategia de adaptacion ER.\n');

end

%% 11. GRAFICA GENERAL DE PONDERACIONES

figure('Color','w','Position',[100 100 1100 550]);

bar(Resumen.Caso,Resumen.MejoraMedia_ER_pct);

hold on;

yline(C.mejora_media_min,'r--','Objetivo propuesto');

yline(MejoraMedia(1),'k--','Controlador inicial');

grid on;
box on;

xlabel('Caso de ponderaciones');

ylabel('Reduccion media RMS con ER [%]');

title('Evaluacion de ponderaciones H infinito');

xticks(1:Ncasos);

exportgraphics(gcf,'ajuste_ponderaciones_er.png','Resolution',300);

%% 12. COMPARACION CON EL CONTROLADOR INICIAL

Tgraf = [];

if ~isempty(Candidato)

    Tgraf = Candidato.Resultados;

    nombre = sprintf('Caso seleccionado %d',CasoSeleccionado);

elseif ~isempty(MejorExploratorio)

    Tgraf = ResultadosCaso{mejor};

    nombre = sprintf('Caso exploratorio %d',mejor);

end

if ~isempty(Tgraf)

    datos = [Rpas.RMSa_pasiva Rer0.RMS_ER Tgraf.RMS_ER];

    figure('Color','w','Position',[100 100 1000 550]);

    bar(S.frecuencias(:),datos);

    grid on;
    box on;

    xlabel('Frecuencia [Hz]');

    ylabel('Aceleracion RMS [m/s^2]');

    legend('Suspension pasiva','H infinito + ER inicial',nombre,'Location','best');

    title('Comparacion del ajuste semiactivo');

    exportgraphics(gcf,'comparacion_ajuste_er.png','Resolution',300);

end

%% 13. GUARDAR RESULTADOS

writetable(Resumen,'resumen_ajuste_ponderaciones.csv');

writetable(Detalle,'detalle_ajuste_ponderaciones.csv');

if ~isempty(Refinamiento)

    writetable(Refinamiento,'verificacion_candidatos.csv');

end

save('resultados_ajuste_ponderaciones.mat','Resumen','Detalle','Refinamiento','Alpha','Pesos','C','Controladores','ResultadosCaso','MejorExploratorio','Candidato','CasoSeleccionado');

fprintf('\n========================================\n');
fprintf(' AJUSTE DE PONDERACIONES FINALIZADO\n');
fprintf('========================================\n');

fprintf('Controlador inicial conservado.\n');

%% ========================================
% FUNCIONES LOCALES
% ========================================

%% FUNCION 1: SIMULACION Y EVALUACION ER

function T = evaluar_ER(M,P,S,Rpas,dt,tolF)

    frecuencias = S.frecuencias(:);

    Nf = numel(frecuencias);

    t = (0:dt:S.Tf)';

    nt = numel(t);

    nk = size(P.Ak,1);

    nx = 5+nk;

    n10 = round(10/dt);

    assert(nt>2*n10,'Duracion insuficiente para el ensayo.');

    % Ultimos 10 segundos

    idx = (nt-n10):(nt-1);

    % Ventana anterior de 10 segundos

    idxAnterior = (nt-2*n10):(nt-n10-1);

    %% CONTROL DEL PASO INTERNO

    lambda = [eig(M.Ap); eig(P.Ak); eig(P.Acl)];

    lambda_max = max(abs(lambda));

    nsub = max(1,ceil(dt*lambda_max/1.5));

    if nsub>16

        error('Dinamica demasiado rapida para el integrador adoptado.');

    end

    h = dt/nsub;

    omega = 2*pi*frecuencias.';

    %% INICIALIZACION

    X = zeros(nx,Nf,nt);

    Z = zeros(nx,Nf);

    %% INTEGRACION RUNGE-KUTTA DE CUARTO ORDEN

    % Cada columna representa una frecuencia.

    for k = 1:nt-1

        for j = 1:nsub

            tk = t(k)+(j-1)*h;

            r1 = dinamica(tk,Z,M,P,S.Ar,omega,tolF);

            r2 = dinamica(tk+h/2,Z+h*r1/2,M,P,S.Ar,omega,tolF);

            r3 = dinamica(tk+h/2,Z+h*r2/2,M,P,S.Ar,omega,tolF);

            r4 = dinamica(tk+h,Z+h*r3,M,P,S.Ar,omega,tolF);

            Z = Z+h*(r1+2*r2+2*r3+r4)/6;

        end

        if any(~isfinite(Z(:)))

            error('Integracion no lineal divergente.');

        end

        X(:,:,k+1) = Z;

    end

    %% ALMACENAMIENTO DE INDICADORES

    RMS_ER = zeros(Nf,1);
    Mejora = zeros(Nf,1);

    Recorrido = zeros(Nf,1);
    RMS_DeltaFz = zeros(Nf,1);

    Fzmin = zeros(Nf,1);

    Vmax = zeros(Nf,1);
    FERmax = zeros(Nf,1);

    ErrorFuerza = zeros(Nf,1);
    Fuera = zeros(Nf,1);

    FactorRecorrido = zeros(Nf,1);
    FactorCarga = zeros(Nf,1);

    ErrorPeriodo = zeros(Nf,1);

    EnergiaNE = zeros(Nf,1);
    PotenciaNegativa = zeros(Nf,1);

    %% EVALUACION POR FRECUENCIA

    for i = 1:Nf

        Xi = squeeze(X(:,i,:)).';

        x = Xi(:,1:4);

        FER = Xi(:,5);

        xK = Xi(:,6:end);

        %% MEDICIONES Y FUERZA SOLICITADA

        y = x*M.Cy.';

        v = xK*P.Ck.'+y*P.Dk.';

        zdef = x(:,1);

        dzdef = x(:,2)-x(:,4);

        %% CARACTERISTICA ER

        rho = tanh(M.k1*zdef+M.c1*dzdef);

        capacidad = M.fc*rho;

        Fmin = min(0,capacidad);

        Fmax = max(0,capacidad);

        %% ADAPTACION FUERZA-PWM

        vlim = min(Fmax,max(Fmin,v));

        u = zeros(nt,1);

        ind = abs(capacidad)>tolF;

        u(ind) = vlim(ind)./capacidad(ind);

        u = min(1,max(0,u));

        assert(all(u>=0 & u<=1),'PWM fuera del intervalo permitido.');

        %% VARIABLES FISICAS

        q = x*M.Cq.'+FER*M.Dqv.';

        a = q(:,1);

        %% ACELERACION RMS

        RMS_ER(i) = sqrt(mean(a(idx).^2));

        Mejora(i) = 100*(1-RMS_ER(i)/Rpas.RMSa_pasiva(i));

        %% RECORRIDO MAXIMO

        Recorrido(i) = 1000*max(abs(q(:,2)));

        FactorRecorrido(i) = Recorrido(i)/Rpas.Recorrido_pasiva_mm(i);

        %% VARIACION DE CARGA VERTICAL

        RMS_DeltaFz(i) = sqrt(mean(q(idx,3).^2));

        FactorCarga(i) = RMS_DeltaFz(i)/Rpas.RMS_DeltaFz_pasiva_N(i);

        Fzmin(i) = min(M.Fz0+q(:,3));

        %% FUERZAS MAXIMAS

        Vmax(i) = max(abs(v));

        FERmax(i) = max(abs(FER));

        %% ERROR RMS DE FUERZA

        errorF = v(idx)-FER(idx);

        ErrorFuerza(i) = sqrt(mean(errorF.^2));

        %% FUERA DEL INTERVALO ESTACIONARIO

        fuera = (v<Fmin-tolF) | (v>Fmax+tolF);

        Fuera(i) = 100*mean(fuera(idx));

        %% COMPROBACION DE PERIODICIDAD

        diferencia = a(idx)-a(idxAnterior);

        rms_diferencia = sqrt(mean(diferencia.^2));

        ErrorPeriodo(i) = 100*rms_diferencia/max(RMS_ER(i),eps);

        %% COMPORTAMIENTO ENERGETICO

        % Fuerza no elastica del amortiguador

        Fne = M.c0*dzdef+FER;

        % Potencia mecanica absorbida

        Pne = Fne.*dzdef;

        % Integracion durante los ultimos 10 segundos

        idxEnergia = (nt-n10):nt;

        EnergiaNE(i) = trapz(t(idxEnergia),Pne(idxEnergia));

        % Porcentaje de potencia absorbida negativa.
        % No constituye una demostracion de pasividad.

        PotenciaNegativa(i) = 100*mean(Pne(idx)<-1e-9);

    end

    %% COMPROBAR RESULTADOS FINITOS

    assert(all(isfinite(RMS_ER)),'Aceleracion RMS no finita.');

    assert(all(isfinite(Mejora)),'Mejora porcentual no finita.');

    assert(all(isfinite(Fzmin)),'Carga vertical no finita.');

    %% CONSTRUIR TABLA DEL CASO

    T = table(frecuencias,RMS_ER);

    T.Properties.VariableNames = {'Frecuencia_Hz','RMS_ER'};

    T.Mejora_pct = Mejora;

    T.Recorrido_mm = Recorrido;

    T.RMS_DeltaFz_N = RMS_DeltaFz;

    T.Fzmin_N = Fzmin;

    T.FuerzaSolicitadaMax_N = Vmax;

    T.FuerzaERMax_N = FERmax;

    T.ErrorFuerza_RMS_N = ErrorFuerza;

    T.Fuera_ER_pct = Fuera;

    T.FactorRecorrido = FactorRecorrido;

    T.FactorCarga = FactorCarga;

    T.ErrorPeriodo_pct = ErrorPeriodo;

    T.EnergiaNoElastica_J = EnergiaNE;

    T.PotenciaNegativa_pct = PotenciaNegativa;

end

%% ========================================
% FUNCION 2: ECUACIONES DIFERENCIALES ER
% ========================================

function dX = dinamica(t,X,M,P,Ar,omega,tolF)

    %% ESTADOS DEL SISTEMA

    x = X(1:4,:);

    FER = X(5,:);

    xK = X(6:end,:);

    %% SALIDAS MEDIDAS

    y = M.Cy*x;

    %% CONTROLADOR H INFINITO

    dxK = P.Ak*xK+P.Bk*y;

    v = P.Ck*xK+P.Dk*y;

    %% VARIABLES MECANICAS

    zdef = x(1,:);

    dzdef = x(2,:)-x(4,:);

    %% MODELO NO LINEAL ER

    rho = tanh(M.k1*zdef+M.c1*dzdef);

    capacidad = M.fc*rho;

    Fmin = min(0,capacidad);

    Fmax = max(0,capacidad);

    %% PROYECCION DE LA FUERZA SOLICITADA

    vlim = min(Fmax,max(Fmin,v));

    %% ADAPTACION A PWM

    u = zeros(size(v));

    ind = abs(capacidad)>tolF;

    u(ind) = vlim(ind)./capacidad(ind);

    u = min(1,max(0,u));

    %% DINAMICA INTERNA DEL AMORTIGUADOR

    dFER = (-FER+capacidad.*u)/M.tau;

    %% PERTURBACION DE CARRETERA

    w = Ar*omega.*cos(omega*t);

    %% DINAMICA MECANICA

    dx = M.Ap*x+M.Bv*FER+M.Ep*w;

    %% SISTEMA AMPLIADO

    dX = [dx; dFER; dxK];

end

%% ========================================
% FUNCION 3: CRITERIOS DE ACEPTACION
% ========================================

function [admisible,objetivo] = verificar_criterios(T,C)

    % Contacto permanente del neumatico

    contacto = all(T.Fzmin_N>0);

    % Aceleracion en cada frecuencia

    aceleracion = all(T.Mejora_pct>=-C.empeoramiento_max);

    % Recorrido relativo

    recorrido = all(T.FactorRecorrido<=C.factor_recorrido_max);

    % Variacion RMS de carga vertical

    carga = all(T.FactorCarga<=C.factor_carga_max);

    % Aproximacion al regimen periodico

    periodicidad = all(T.ErrorPeriodo_pct<=C.periodicidad_max);

    % Admisibilidad general

    admisible = contacto && aceleracion && recorrido && carga && periodicidad;

    % Objetivo minimo de desempeno

    objetivo = admisible && mean(T.Mejora_pct)>=C.mejora_media_min;

end