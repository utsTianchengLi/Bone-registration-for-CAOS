% Replication demo (not by the authors): run main_registration_realdata.m as it
% is, then compare its numbers with Table V of the paper (EM tracking, hip).
1;
warning ('off', 'Octave:shadowed-function');
setenv ('T_START', sprintf ('%.6f', time ()));   % the script does "clear all"
main_registration_realdata
elapsed = time () - str2double (getenv ('T_START'));

tre = @(R, t) vecnorm (R*keyEM' + t - hip_keypoints');
tre0 = tre (R_icp, T_icp);
tre1 = tre (R_result, t_result);

% The script indexes ALL points with the inliers of the REDUCED set; id holds
% the original indices of the points kept.
Error_sdf_id = Dist_2PTs (ver, Contour_Result(:,id)');
Error_sdf_all = Dist_2PTs (ver, Contour_Result');
Error_sdf_0 = Dist_2PTs (ver, Contour_initial_all');
sdf_in = abs (DTgrid (Contour_Result(1,id), Contour_Result(2,id), Contour_Result(3,id)));

printf ('\n[demo] whole script incl. loading and drawing: %.1f s\n', elapsed);
printf ('[demo] points %d, kept %d, removed %d, outlier rounds %d, iterations in last round %d\n', ...
        columns (Contour_Partial), numel (id), columns (Contour_Partial) - numel (id), outK, Mk);
printf ('[demo] TRE per target [mm]:'); printf (' %.2f', tre1); printf ('\n');
printf ('[demo] mean TRE: 3-landmark start %.3f mm -> registered %.3f mm (paper, EM hip: 2.719)\n', mean (tre0), key_error);
printf ('[demo] distance to mesh vertices: script''s Error_sdf %.3f mm (paper CD, EM hip: 0.662)\n', Error_sdf);
printf ('[demo]   same, points really kept %.3f mm; all points %.3f mm; all points at the start pose %.3f mm\n', ...
        Error_sdf_id, Error_sdf_all, Error_sdf_0);
printf ('[demo] |SDF| of the kept points: mean %.3f mm, max %.3f mm\n', mean (sdf_in), max (sdf_in));

out = getenv ('OUT_DIR');
fid = fopen (fullfile (out, 'result.csv'), 'w');
fprintf (fid, 'tre_start_mm,tre_mm,error_sdf_mm,error_sdf_kept_mm,points,kept\n%.4f,%.4f,%.4f,%.4f,%d,%d\n', ...
         mean (tre0), key_error, Error_sdf, Error_sdf_id, columns (Contour_Partial), numel (id));
fclose (fid);
names = {'input', 'initial_guess', 'result'};
for i = 1:3
  print (i, fullfile (out, [names{i} '.png']), '-dpng', '-r100');
end

ok = key_error <= 3.40 && Error_sdf <= 0.83 && key_error < mean (tre0);
if ok
  verdict = 'PASS';
else
  verdict = 'FAIL';
end
printf ('[demo] RESULT: %s (TRE %.3f <= 3.40 mm, distance %.3f <= 0.83 mm, TRE better than the start)\n', verdict, key_error, Error_sdf);
close all
exit (double (! ok));
