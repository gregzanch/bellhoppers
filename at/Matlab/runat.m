function runat( program, args, nthreads )

% Run one of the Acoustics Toolbox Fortran programs and stop with an error if it fails
%
% usage: runat( program, args )
%        runat( program, args, nthreads )
%
% program   program name without the extension ('bellhop', 'kraken', ...), found as
%           program.exe on the Matlab path; or the full path of an executable
% args      the rest of the command line, usually the file root; quote a name that
%           contains blanks: [ '"' filename '"' ]
% nthreads  optional number of OpenMP threads for this run (sets OMP_NUM_THREADS
%           for the program only)
%
% The program's console output is shown in the command window as it runs.
% A program that stops with a fatal error exits with a non-zero status; runat then
% raises an error that names the program and points to its print file.

if any( program == '/' | program == '\' )   % a path, e.g. from which( 'krakenc.exe' )
   exe = program;
else
   exe = which( [ program '.exe' ] );
   if ( isempty( exe ) )
      error( '%s.exe not found in your Matlab path', program )
   end
end

% An OMP_NUM_THREADS that is set but empty makes the OpenMP runtime complain
% ("Invalid value for environment variable OMP_NUM_THREADS"); remove it
if ( isempty( getenv( 'OMP_NUM_THREADS' ) ) && exist( 'unsetenv' ) > 0 ) %#ok<EXIST>
   unsetenv( 'OMP_NUM_THREADS' );
end

cmd = [ '"' exe '" ' args ];

% The thread count is set for the program's command only; Matlab's own environment is not changed
if ( nargin >= 3 && ~isempty( nthreads ) )
   n = num2str( nthreads );
   if ( ispc )
      cmd = [ 'set "OMP_NUM_THREADS=' n '" && ' cmd ];
   else
      cmd = [ 'OMP_NUM_THREADS=' n ' ' cmd ];
   end
end

status = system( cmd, '-echo' );

if ( status ~= 0 )
   [ ~, name ] = fileparts( exe );
   error( '%s failed (exit status %d) running: %s\nSee the print file (.prt) for details.', ...
      name, status, args )
end
