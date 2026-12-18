
function scooter( filename )

% run the SCOOTER program
%
% usage: scooter( filename )
% where filename is the environmental file

runat( 'scooter', [ '"' filename '"' ], 8 );   % 8 OpenMP threads

% Fortran fields routine
% This version is more efficient in its memory usage
% It is not maintained.

%runfields = which( 'fields.exe' );
%eval( [ '! "' runfields '" ' filename ] );

% Matlab fields routine
% Much simpler code and, because of auto-parallization in Matlab is often faster
% It also allows an irregular grid of receiver ranges since it does a DFT rather than an FFT

fieldsco( [ filename '.grn' ] );
