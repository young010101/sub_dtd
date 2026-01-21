N = 5000;
h = waitbar(0,'Processing...');
t0 = tic;

for i = 1:N
    % --- your work ---
    pause(0.001);

    if mod(i,50)==0 || i==N
        waitbar(i/N, h, sprintf('%d/%d (%.1f%%) | elapsed %.1fs', ...
            i, N, 100*i/N, toc(t0)));
        drawnow limitrate;   % ���� UI ����
    end
end

close(h);
%%
N = 100000;
t0 = tic;
lastPct = -1;

for i = 1:N
    % --- your work ---

    pct = floor(100*i/N);
    if pct ~= lastPct && (mod(pct,1)==0)  % �� 1% ��������
        fprintf('\rProgress: %3d%% | %d/%d | elapsed %.1fs', pct, i, N, toc(t0));
        lastPct = pct;
    end
end
fprintf('\nDone. Total %.1fs\n', toc(t0));
%%
N = 2000;
dq = parallel.pool.DataQueue;
cnt = 0; t0 = tic;
afterEach(dq, @(~) update());

parfor i = 1:N
    % --- your work ---
    send(dq, 1);
end
fprintf('\nDone. Total %.1fs\n', toc(t0));

function update()
    cnt = cnt + 1;
    if mod(cnt,50)==0 || cnt==N
        fprintf('\rProgress: %3.1f%% | %d/%d | elapsed %.1fs', ...
            100*cnt/N, cnt, N, toc(t0));
    end
end
