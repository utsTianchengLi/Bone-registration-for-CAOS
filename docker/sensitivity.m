% Replication test (not by the authors): start the registration from other poses.
% The authors' estimator loop (cut out of main_registration_realdata.m by
% run_demo.sh) works point by point and is slow in Octave, so the sweep uses
% estimate_fast, a vectorised copy written for the replication. Both are run on
% the authors' start and on one pose for some offsets, to compare them.
% The paper says (Discussion): "quite robust to inaccurate initial translation,
% but does require a reasonable initial rotation". No numbers are given there.
1;
warning ('off', 'Octave:shadowed-function');
warning ('off', 'Octave:nearly-singular-matrix');
warning ('off', 'Octave:singular-matrix');
addpath (getenv ('EST_DIR'));

function [RR, TT, kept, iters] = estimate (XX0, Partial_new, G)
  DTgrid = G.D;  GXgrid = G.X;  GYgrid = G.Y;  GZgrid = G.Z;
  n = columns (Partial_new);
  authors_estimator;
  kept = numel (id);
  iters = Mk;
end

function [RR, TT, kept, iters] = estimate_fast (XX0, Q, G)
  RR = eul2rotm (XX0(1:3));  TT = XX0(4:6)';
  for rounds = 1:10
    for it = 1:100
      y = RR*Q;  x = y + TT;
      d = G.D (x(1,:), x(2,:), x(3,:));
      g = [G.X(x(1,:), x(2,:), x(3,:)); G.Y(x(1,:), x(2,:), x(3,:)); G.Z(x(1,:), x(2,:), x(3,:))];
      w = 1 ./ (1 + d.^2);
      J = (w .* [cross(y, g, 1); g])';
      delta = (J'*J) \ (-J'*(w.*d)');
      RR = expm (VectortoSkew (delta(1:3)))*RR;
      TT = TT + delta(4:6);
      if sum (delta.^2) <= 1e-8
        break;
      end
    end
    if ! any (w < 0.1)
      break;
    end
    Q = Q(:, w > 0.1);
  end
  kept = columns (Q);
  iters = it;   % 100 = the last round stopped at the limit, not converged
end

function R = about (ax, deg)
  R = expm (VectortoSkew (ax/norm (ax)*deg*pi/180));
end

fea = importdata ('real_hip_fea.csv');
keyEM = fea.data(4:13,4:6);
P = importdata ('hip1.csv');
P = P.data(:,4:6)';
load ('Gsdf_hip.mat');
G.D = griddedInterpolant (XX, YY, ZZ, DT);
G.X = griddedInterpolant (XX, YY, ZZ, FX);
G.Y = griddedInterpolant (XX, YY, ZZ, FY);
G.Z = griddedInterpolant (XX, YY, ZZ, FZ);

% The landmark constants are read from the authors' script, not copied.
src = fileread ('main_registration_realdata.m');
grab = @(name) reshape (sscanf (regexprep (regexp (src, [name '\s*=\s*\[([^\]]*)\]'], 'tokens', 'once'){1}, '[,;]', ' '), '%f'), 3, [])';
Tar_fea = grab ('Tar_fea');
hip_keypoints = grab ('hip_keypoints');

start = correspondenceICP (Tar_fea, fea.data(1:3,4:6)');
R0 = eul2rotm (start(1:3));  t0 = start(4:6)';
tre = @(R, t) mean (vecnorm (R*keyEM' + t - hip_keypoints'));
c = R0*mean (P, 2) + t0;     % turn about the centre of the points

tic;
[R, t, kept] = estimate (start, P, G);
printf ('[sens] own 3-landmark start: TRE %.3f mm, kept %d, estimator time %.2f s\n', tre (R, t), kept, toc);
tic;
[Rf, tf, keptf] = estimate_fast (start, P, G);
printf ('[sens] same start, vectorised copy: TRE %.3f mm, kept %d, estimator time %.3f s\n', tre (Rf, tf), keptf, toc);
printf ('[sens] largest difference to the authors'' loop (R, t [mm]): %.1e\n', max (abs ([Rf(:) - R(:); tf - t])));

rand ('twister', 1);  randn ('twister', 1);
trials = 50;
tests = {'rotation [deg]', [10 20 30 45 60 90]; 'translation [mm]', [10 20 40 80]};
out = fopen (fullfile (getenv ('OUT_DIR'), 'sensitivity.csv'), 'w');
fprintf (out, 'kind,size,trial,start_tre_mm,tre_mm,kept\n');
for k = 1:rows (tests)
  for m = tests{k,2}
    e = nan (1, trials);
    for q = 1:trials
      d = randn (3, 1);
      if k == 1
        dR = about (d, m);
        Rs = dR*R0;  ts = dR*(t0 - c) + c;
      else
        Rs = R0;  ts = t0 + m*d/norm (d);
      end
      kept = 0;
      try
        [R, t, kept] = estimate_fast ([rotm2eul(Rs), ts'], P, G);
        if q == 1 && (k == 2 || m <= 10)
          [~, ~, ~, itf] = estimate_fast ([rotm2eul(Rs), ts'], P, G);
          [Rn, tn] = estimate_fast ([rotm2eul(Rs), ts' + 1e-10], P, G);
          [Ra, ta, kepta, ita] = estimate ([rotm2eul(Rs), ts'], P, G);
          printf ('[sens]   check, %s %g: authors'' loop TRE %.4f, kept %d, %d it.; copy TRE %.4f, kept %d, %d it.; copy from a start moved by 1e-10 mm TRE %.4f\n', ...
                  tests{k,1}, m, tre (Ra, ta), kepta, ita, tre (R, t), kept, itf, tre (Rn, tn));
        end
        e(q) = tre (R, t);
      catch err
        printf ('[sens]   estimator error: %s\n', err.message);
      end
      fprintf (out, '%s,%g,%d,%.3f,%.3f,%d\n', tests{k,1}, m, q, tre (Rs, ts), e(q), kept);
    end
    printf ('[sens] extra %s %3g: %d of %d reach TRE <= 3.40 mm; TRE [mm]: min %.2f, median %.2f, max %.2f\n', ...
            tests{k,1}, m, sum (e <= 3.40), trials, min (e), median (e), max (e));
    fflush (stdout);
  end
end
fclose (out);
exit (0);
