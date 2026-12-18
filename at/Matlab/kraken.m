function kraken( filename )

% run the KRAKEN program
%
% usage: kraken( filename )
% where filename is the environmental file (without the extension)

runat( 'kraken', [ '"' filename '"' ], 8 );   % 8 OpenMP threads

% run field to sum the modes and compute the pressure field

% Fortran version
%runfield = which( 'field.exe' );
%eval( [ '! "' runfield '" ' filename ] );

% Matlab version
field( filename );
