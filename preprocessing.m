% 원본 파일
files = {
    'ooi-bottom-pressure.nc'
    'ooi-seawater-temp05.nc'
};

% 출력 파일
outputs = {
    'pressure_subset.nc'
    'temperature_subset.nc'
};

% UTC 구간
startTime = datetime(2026,7,28,18,0,0,'TimeZone','UTC');
endTime   = datetime(2026,10,29,3,59,0,'TimeZone','UTC');

startUnix = posixtime(startTime);
endUnix   = posixtime(endTime);

for f = 1:numel(files)

    src = files{f};
    dst = outputs{f};

    % 시간 인덱스
    time = ncread(src, 'time');
    idx = find(time >= startUnix & time <= endUnix);

    if isempty(idx)
        error('선택한 시간 구간에 데이터가 없습니다: %s', src);
    end

    % 원본 파일 정보
    info = ncinfo(src);

    if isfile(dst)
        delete(dst);
    end

    % 각 변수 복사
    for v = 1:numel(info.Variables)

        var = info.Variables(v);
        name = var.Name;

        % 현재 OOI 파일은 모든 변수가 row 차원 사용
        data = ncread(src, name);
        data = data(idx);

        % 변수 생성
        nccreate(dst, name, ...
            'Dimensions', {'row', numel(idx)}, ...
            'Datatype', var.Datatype, ...
            'Format', 'netcdf4');

        % 데이터 저장
        ncwrite(dst, name, data);

        % 변수 속성 복사
        for a = 1:numel(var.Attributes)
            att = var.Attributes(a);

            % 자동 관리되는 FillValue 속성은 제외
            if strcmp(att.Name, '_FillValue')
                continue;
            end

            ncwriteatt(dst, name, att.Name, att.Value);
        end
    end

    fprintf('%s 저장 완료: %d개 관측 시각\n', ...
        dst, numel(idx));
end