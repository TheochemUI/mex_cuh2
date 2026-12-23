function ref = cuh2_reference()
% Reference configuration of the CuH2 potential with its energy and forces.
%
% data/test_vals.mat holds the positions R, the atomic numbers atm_nrs and the
% box. The energy and the forces are the values of the same configuration in
% the C++ tests of rgpot, CppCore/tests/CuH2PotTest.cc.
here = fileparts(mfilename('fullpath'));
ref = load(fullfile(here, '..', 'data', 'test_vals.mat'));
ref.energy = -2.7114096242662238;
ref.forces = [ 1.4919411183978113, -3.9273058476626193E-004,  1.8260603127768336E-004; ...
              -1.4919411183978113,  3.9273058476626193E-004, -1.8260603127768336E-004; ...
              -4.9118653085630006, -1.3944215503304855E-005,  4.7990036210569753E-006; ...
               4.9118653085630006,  1.3944215503304855E-005, -4.7990036210569753E-006];
% Rounding error of a sum like this one: about 200 operations on terms of the
% potential that stay below 10 eV for four atoms.
ref.tol = 200 * eps(10);
end
