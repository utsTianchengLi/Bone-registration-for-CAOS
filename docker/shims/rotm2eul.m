function e = rotm2eul (R)
% Replication shim (not by the authors): Robotics System Toolbox rotm2eul,
% default 'ZYX' order, one matrix; returns [z y x] in radians.
sy = hypot (R(1,1), R(2,1));
if sy > 10*eps
  e = [atan2(R(2,1), R(1,1)), atan2(-R(3,1), sy), atan2(R(3,2), R(3,3))];
else
  e = [0, atan2(-R(3,1), sy), atan2(-R(2,3), R(2,2))];
end
end
