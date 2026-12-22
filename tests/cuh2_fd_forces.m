function [F, bound] = cuh2_fd_forces(R, Z, box, h, tol)
% Forces from central differences of the energy, with a bound on their error.
%
% F uses the step h/2. The truncation error of a central difference falls with
% the square of the step, so the estimate at h/2 is off by a third of its
% difference to the estimate at h; the bound takes the whole difference. The
% second part of the bound is the rounding error tol of an energy over the step.
F = central(R, Z, box, h / 2);
bound = abs(central(R, Z, box, h) - F) + 2 * tol / h;
end

function F = central(R, Z, box, h)
F = zeros(size(R));
for k = 1:numel(R)
  up = R;
  up(k) = up(k) + h;
  down = R;
  down(k) = down(k) - h;
  E_up = cuh2_mex(up, Z, box);
  E_down = cuh2_mex(down, Z, box);
  F(k) = -(E_up.energy - E_down.energy) / (2 * h);
end
end
