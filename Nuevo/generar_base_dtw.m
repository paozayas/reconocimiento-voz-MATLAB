clc; clear;

% 1. Seleccionar la carpeta principal de la usuaria (con las 6 subcarpetas)
carpetaBase = uigetdir(pwd, 'Selecciona la carpeta principal de la Usuaria');
if isequal(carpetaBase, 0)
    disp('Operación cancelada.');
    return;
end

comandos = {'Abrir', 'Cerrar', 'Encender', 'Apagar', 'Iniciar', 'Detener'};

% Parámetros idénticos a la Etapa A de la interfaz
fm_objetivo = 16000;
fp = 0.95;              % Factor de preénfasis
tv = 256;               % Ventana de segmentación (16 ms)
L = 400;                % Tamaño de trama LPCC (25 ms)
paso = 160;             % Avance entre tramas (10 ms)
p = 19;                 % Orden LPC y número de LPCC
ventana = hamming(L);
[b, a] = butter(4, 3800 / (fm_objetivo / 2), 'low');

% Celda donde se guardarán todas las matrices de los 6 comandos
% base_datos{1} tendrá las matrices de 'Abrir', base_datos{2} las de 'Cerrar', etc.
base_datos = cell(1, length(comandos));

for c = 1:length(comandos)
    carpetaCmd = fullfile(carpetaBase, comandos{c});
    
    if ~isfolder(carpetaCmd)
        carpetaCmd = uigetdir(carpetaBase, ['Selecciona la carpeta para: ', comandos{c}]);
        if isequal(carpetaCmd, 0)
            error('Faltó seleccionar la carpeta del comando %s.', comandos{c});
        end
    end
    
    archivos = dir(fullfile(carpetaCmd, '*.wav'));
    if isempty(archivos)
        error('No se encontraron archivos .wav en: %s', carpetaCmd);
    end
    
    plantillas_comando = {}; % Lista de matrices para este comando
    
    for idx_arch = 1:length(archivos)
        rutaAudio = fullfile(carpetaCmd, archivos(idx_arch).name);
        [m, fm_archivo] = audioread(rutaAudio);
        
        % --- PASO 1: Estandarizar canal, frecuencia y filtrar ---
        if size(m, 2) > 1
            m = mean(m, 2);
        end
        if fm_archivo ~= fm_objetivo
            m = resample(m, fm_objetivo, fm_archivo);
        end
        if max(abs(m)) == 0
            continue;
        end
        
        m = m / max(abs(m));
        m = filtfilt(b, a, m);
        m = m / max(abs(m));
        
        % --- PASO 2: Preénfasis ---
        mnp = m;
        for n = length(mnp):-1:2
            mnp(n) = mnp(n) - (fp * mnp(n-1));
        end
        mnp = mnp / max(abs(mnp));
        
        % --- PASO 3: Energía, cruces por cero y segmentación ---
        nv = fix(length(mnp) / tv);
        e = zeros(1, nv);
        cz = zeros(1, nv);
        
        for n = 0:nv-1
            inicio = (n * tv) + 1;
            fin = (n + 1) * tv;
            trama_seg = mnp(inicio:fin);
            
            e(n+1) = sum(trama_seg.^2);
            for k = 1:tv-1
                if (trama_seg(k) * trama_seg(k+1)) < 0
                    cz(n+1) = cz(n+1) + 1;
                end
            end
        end
        
        if max(e) > 0, e = e / max(e); end
        if max(cz) > 0, cz = cz / max(cz); end
        
        umbral_e = 0.05;
        vef = nv;
        for n = 1:nv
            if e(n) >= umbral_e, vef = n; end
        end
        vei = 1;
        for n = nv:-1:1
            if e(n) >= umbral_e, vei = n; end
        end
        
        umbral_cz = 0.20;
        vi = vei;
        for n = vei:-1:max(1, vei-6)
            if cz(n) >= umbral_cz, vi = n; end
        end
        vf = vef;
        for n = vef:min(nv, vef+6)
            if cz(n) >= umbral_cz, vf = n; end
        end
        
        idx_ini = max(1, tv * (vi - 2));
        idx_fin = min(length(mnp), tv * (vf + 2));
        m_seg = mnp(idx_ini:idx_fin);
        m_seg = m_seg / max(abs(m_seg));
        
        % --- PASO 4 (ETAPA A): Matriz LPCC por tramas ---
        m_seg = m_seg(:);
        if length(m_seg) < L
            m_seg = [m_seg; zeros(L - length(m_seg), 1)]; %#ok<AGROW>
        end
        
        num_tramas = fix((length(m_seg) - L) / paso) + 1;
        matriz_lpcc = zeros(p, num_tramas);
        
        for t = 1:num_tramas
            ini_t = (t - 1) * paso + 1;
            fin_t = ini_t + L - 1;
            trama = m_seg(ini_t:fin_t) .* ventana;
            
            if max(abs(trama)) == 0
                continue;
            end
            
            se = lpc(trama, p);
            if any(isnan(se))
                continue;
            end
            alpha = -se(2:end);
            
            lpcc_trama = zeros(1, p);
            for m_idx = 1:p
                suma = 0;
                for k = 1:m_idx-1
                    suma = suma + (k / m_idx) * lpcc_trama(k) * alpha(m_idx - k);
                end
                lpcc_trama(m_idx) = alpha(m_idx) + suma;
            end
            
            matriz_lpcc(:, t) = lpcc_trama';
        end
        
        % Guardar la matriz de este audio en la celda del comando
        plantillas_comando{end+1} = matriz_lpcc; %#ok<AGROW>
    end
    
    base_datos{c} = plantillas_comando;
    fprintf('Comando "%s": %d matrices guardadas.\n', comandos{c}, length(plantillas_comando));
end

% 2. Guardar el archivo .mat en la misma carpeta donde está tu interfaz (.mlapp)
[archivoGuardar, rutaGuardar] = uiputfile('plantillas_DTW_Usuaria1.mat', 'Guardar base de plantillas DTW');
if ~isequal(archivoGuardar, 0)
    save(fullfile(rutaGuardar, archivoGuardar), 'base_datos', 'comandos');
    fprintf('\n¡Listo! Archivo guardado en: %s\n', fullfile(rutaGuardar, archivoGuardar));
end