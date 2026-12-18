function sparc( filename )

% run the SPARC program
%
% usage: sparc( filename )
% where filename is the environmental file

runat( 'sparc', [ '"' filename '"' ] );