clc; clear;

% 1. Seleccionar la carpeta principal de la usuaria (que contiene las 6 subcarpetas)
carpetaBase = uigetdir(pwd, 'Selecciona la carpeta principal de la Usuaria');
if isequal(carpetaBase, 0)
    disp('Operación cancelada.');
    return;
end

comandos = {'Abrir', 'Cerrar', 'Encender', 'Apagar', 'Iniciar', 'Detener'};
variables = {'cabr', 'ccer', 'cenc', 'capa', 'cini', 'cdet'};

fm_objetivo = 16000;
fp = 0.95;          % Factor de preénfasis
tv = 256;           % Tamaño de ventana (16 ms)
p = 19;             % Orden LPC y número de LPCC
[b, a] = butter(4, 3800 / (fm_objetivo / 2), 'low'); % Filtro pasa-bajas

fprintf('\n==============================================================\n');
fprintf('COPIA Y PEGA ESTAS LÍNEAS EN EL BOTÓN DE TU USUARIA EN APP DESIGNER:\n');
fprintf('==============================================================\n\n');

for c = 1:length(comandos)
    carpetaCmd = fullfile(carpetaBase, comandos{c});
    
    % Si no existe la subcarpeta con ese nombre, pide seleccionarla manualmente
    if ~isfolder(carpetaCmd)
        carpetaCmd = uigetdir(carpetaBase, ['Selecciona la carpeta para: ', comandos{c}]);
        if isequal(carpetaCmd, 0)
            error('Faltó seleccionar la carpeta del comando %s.', comandos{c});
        end
    end
    
    archivos = dir(fullfile(carpetaCmd, '*.wav'));
    if isempty(archivos)
        error('No se encontraron archivos .wav en la carpeta: %s', carpetaCmd);
    end
    
    matriz_lpcc = []; % Aquí se guardarán los vectores de todos los audios del comando
    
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
            continue; % Saltar si el archivo está completamente en silencio
        end
        
        m = m / max(abs(m));
        m = filtfilt(b, a, m);
        m = m / max(abs(m));
        
        % --- PASO 2: Preénfasis corregido ---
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
            trama = mnp(inicio:fin);
            
            e(n+1) = sum(trama.^2);
            for k = 1:tv-1
                if (trama(k) * trama(k+1)) < 0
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
        
        % Ventana de Hamming
        m_win = m_seg .* hamming(length(m_seg));
        
        % --- PASO 4: LPC y conversión a LPCC (19 coeficientes) ---
        se = lpc(m_win, p);
        alpha = -se(2:end);
        lpcc = zeros(1, p);
        
        for m_idx = 1:p
            suma = 0;
            for k = 1:m_idx-1
                suma = suma + (k / m_idx) * lpcc(k) * alpha(m_idx - k);
            end
            lpcc(m_idx) = alpha(m_idx) + suma;
        end
        
        matriz_lpcc = [matriz_lpcc; lpcc]; %#ok<AGROW>
    end
    
    % Promedio de todos los audios procesados para este comando
    plantilla_promedio = mean(matriz_lpcc, 1);
    
    % Imprimir la línea lista para copiar y pegar en App Designer
    fprintf('%s = [', variables{c});
    fprintf('%.9f ', plantilla_promedio);
    fprintf(']; %% (%d audios procesados)\n', size(matriz_lpcc, 1));
end

fprintf('\n==============================================================\n');