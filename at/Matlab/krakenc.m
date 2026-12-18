function krakenc( filename )

% run the KRAKENC program
%
% usage: krakenc( filename )
% where filename is the environmental file


runat( 'krakenc', [ '"' filename '"' ] );

%runfield = which( 'field.exe' );
%eval( [ '! "' runfield '" ' filename ] );

field( filename );
