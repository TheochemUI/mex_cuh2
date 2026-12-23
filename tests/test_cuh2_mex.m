% Checks of the cuh2_mex gateway. Every section is one test for MATLAB's
% runtests; GNU Octave runs the whole script and stops at the first failure.
%
% Energies are in eV, lengths in Angstrom.

ref = cuh2_reference();

% Two Cu and two H atoms close enough for every pair term of the potential, on
% coordinates without any symmetry, so that a mix-up of atoms or of x, y and z
% changes the numbers. No pair is near the cutoff at 6.1.
mixed.R = [2.10, 3.05, 4.02; 4.45, 3.60, 4.71; 3.31, 5.12, 5.25; 3.98, 5.70, 5.61];
mixed.Z = int32([29, 29, 1, 1]);
mixed.box = diag([13.0, 14.5, 17.0]);

%% Reference energy and forces
EF = cuh2_mex(ref.R, ref.atm_nrs, ref.box);
assert(isequal(size(EF.forces), [4, 3]), 'forces must be one x, y, z per atom');
assert(abs(EF.energy - ref.energy) <= ref.tol, ...
       'energy %.17g, expected %.17g', EF.energy, ref.energy);
assert(max(abs(EF.forces(:) - ref.forces(:))) <= ref.tol, ...
       'largest force error %g', max(abs(EF.forces(:) - ref.forces(:))));

%% Forces are minus the gradient of the energy
EF = cuh2_mex(mixed.R, mixed.Z, mixed.box);
[F_fd, bound] = cuh2_fd_forces(mixed.R, mixed.Z, mixed.box, 1e-3, ref.tol);
assert(all(bound(:) < 1e-3), 'the finite differences are too coarse to test anything');
assert(all(abs(EF.forces(:) - F_fd(:)) <= bound(:)), ...
       'largest force error %g', max(abs(EF.forces(:) - F_fd(:))));

%% Rows can come in any order of the elements
EF = cuh2_mex(mixed.R, mixed.Z, mixed.box);
order = [4, 2, 3, 1];
EF_perm = cuh2_mex(mixed.R(order, :), mixed.Z(order), mixed.box);
assert(abs(EF_perm.energy - EF.energy) <= ref.tol, ...
       'the energy depends on the order of the rows');
assert(max(max(abs(EF_perm.forces - EF.forces(order, :)))) <= ref.tol, ...
       'row i of the forces must belong to row i of the positions');

%% Lattice translations change nothing
EF = cuh2_mex(mixed.R, mixed.Z, mixed.box);
shifts = [1, 0, -1; 0, -2, 0; 3, 1, 0; -1, 0, 2];
EF_shift = cuh2_mex(mixed.R + shifts * mixed.box, mixed.Z, mixed.box);
% The shift rounds each of the 12 coordinates by less than eps(32), and the
% second derivatives of the energy are below 20 eV/Angstrom^2 here.
tol = 12 * 20 * eps(32);
assert(abs(EF_shift.energy - EF.energy) <= tol);
assert(max(abs(EF_shift.forces(:) - EF.forces(:))) <= tol);

%% The largest system of the kernel is accepted
[x, y, z] = ndgrid(0:9, 0:9, 0:4);
EF = cuh2_mex(2.6 * [x(:), y(:), z(:)], repmat(int32(29), 500, 1), diag([26, 26, 40]));
assert(isequal(size(EF.forces), [500, 3]));
assert(all(isfinite([EF.energy; EF.forces(:)])));

%% Invalid input raises an error and does not end the host program
R = mixed.R;
Z = mixed.Z;
box = mixed.box;
type_id = 'MATLAB:cuh2pot:invalidT';
box_id = 'MATLAB:cuh2pot:invalidBox';
sheared = box;
sheared(2, 1) = 0.5;
not_finite = R;
not_finite(2, 3) = NaN;
coincident = R;
coincident(3, :) = [3.25, 5.125, 5.25];
coincident(4, :) = [3.25 + 13.0, 5.125, 5.25];
% Folding rounds the second position to the far edge of the box
at_the_edge = R;
at_the_edge(3, :) = [0, 5.125, 5.25];
at_the_edge(4, :) = [-1e-20, 5.125, 5.25];
cases = { ...
  {R, Z}, 'MATLAB:cuh2pot:invalidNumInputs'; ...
  {R', Z, box}, type_id; ...
  {single(R), Z, box}, type_id; ...
  {R + 1i, Z, box}, type_id; ...
  {sparse(R), Z, box}, type_id; ...
  {not_finite, Z, box}, type_id; ...
  {zeros(0, 3), zeros(0, 1, 'int32'), box}, type_id; ...
  {R, double(Z), box}, type_id; ...
  {R, uint32(Z), box}, type_id; ...
  {R, Z(1:3), box}, type_id; ...
  {R, int32([29, 29, 1, 8]), box}, type_id; ...
  {R, Z, diag(box)}, type_id; ...
  {R, Z, sparse(box)}, type_id; ...
  {R, Z, sheared}, box_id; ...
  {R, Z, diag([13.0, 0, 17.0])}, box_id; ...
  {R, Z, diag([13.0, Inf, 17.0])}, box_id; ...
  {coincident, Z, box}, 'MATLAB:cuh2pot:coincidentAtoms'; ...
  {at_the_edge, Z, box}, 'MATLAB:cuh2pot:coincidentAtoms'; ...
  {rand(501, 3), repmat(int32(29), 501, 1), box}, 'MATLAB:cuh2pot:tooManyAtoms'};
for k = 1:size(cases, 1)
  id = cuh2_error_id(1, cases{k, 1}{:});
  assert(strcmp(id, cases{k, 2}), 'case %d: got "%s", expected "%s"', k, id, cases{k, 2});
end
assert(strcmp(cuh2_error_id(2, R, Z, box), 'MATLAB:cuh2pot:maxlhs'));
