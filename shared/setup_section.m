function [p, figdir] = setup_section(script_path)
%SETUP_SECTION  Common start for every section script.
%   [p, figdir] = setup_section(mfilename('fullpath'))
%   - loads the control package in Octave
%   - returns the shared parameters p (see params.m)
%   - returns (and creates) a figures/ folder next to the calling script
if exist('OCTAVE_VERSION', 'builtin'), pkg load control; end
p = params();
figdir = fullfile(fileparts(script_path), 'figures');
if ~exist(figdir, 'dir'), mkdir(figdir); end
end
