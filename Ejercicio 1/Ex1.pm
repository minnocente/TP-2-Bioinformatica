#!/usr/bin/env perl
use strict;
use warnings;
use FindBin qw($Bin);
use File::Spec;

# Ejercicio 1: traduccion de mRNA GenBank en los seis marcos.
# Perl estandar: no requiere instalar BioPerl.
# Uso: perl Ex1.pm [entrada.gb] [salida.fas]
die "Uso: perl Ex1.pm [entrada.gb] [salida.fas]\n" if @ARGV > 2;
my $entrada = shift @ARGV // File::Spec->catfile($Bin, 'sequence.gb');
my $salida  = shift @ARGV // File::Spec->catfile($Bin, 'GJB2_6_marcos.fas');
die "Entrada y salida deben ser archivos diferentes.\n"
    if File::Spec->rel2abs($entrada) eq File::Spec->rel2abs($salida);

# Codigo genetico estandar (tabla 1). Orden de bases: T, C, A, G.
my @bases = qw(T C A G);
my @aa = split //, 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG';
my %codigo;
for my $a (@bases) {
    for my $b (@bases) {
        for my $c (@bases) { $codigo{"$a$b$c"} = shift @aa; }
    }
}

open my $in, '<', $entrada or die "No se puede leer $entrada: $!\n";
my @registros;
{
    local $/ = "\n//";
    while (my $registro = <$in>) {
        next unless $registro =~ /\S/;
        # Despues del ultimo // puede quedar solamente un salto de linea.
        next if $registro =~ /^\s*$/;
        my ($id) = $registro =~ /^VERSION\s+(\S+)/m;
        ($id) = $registro =~ /^ACCESSION\s+(\S+)/m unless defined $id;
        die "Registro sin identificador GenBank.\n" unless defined $id;
        my ($dna) = $registro =~ /^ORIGIN[^\n]*\n(.*?)(?:\/\/|\z)/ms;
        die "El registro $id no contiene ORIGIN.\n" unless defined $dna;
        $dna =~ s/[\s\d]//g;
        $dna = uc $dna;
        $dna =~ tr/U/T/;
        die "Secuencia vacia o con caracteres no validos en $id.\n"
            unless $dna =~ /\A[ACGTRYSWKMBDHVN]+\z/;
        die "La secuencia $id tiene menos de 3 nucleotidos.\n" if length($dna) < 3;
        my ($longitud) = $registro =~ /^LOCUS\s+\S+\s+(\d+)\s+bp/m;
        die "Longitud distinta de LOCUS en $id.\n"
            if defined($longitud) && length($dna) != $longitud;
        push @registros, [$id, $dna];
    }
}
close $in;
die "No se encontraron secuencias GenBank.\n" unless @registros;
open my $out, '>', $salida or die "No se puede escribir $salida: $!\n";
for my $registro (@registros) {
    my ($id, $dna) = @$registro;
    my $reversa = reverse $dna;
    $reversa =~ tr/ACGTRYSWKMBDHVN/TGCAYRSWMKVHDBN/;
    print "$id: ", length($dna), " nucleotidos\n";
    for my $signo ('+', '-') {
        my $hebra = $signo eq '+' ? $dna : $reversa;
        for my $marco (1..3) {
            my $proteina = '';
            # Se descartan solo las bases finales que no completan un codon.
            for (my $i = $marco - 1; $i + 2 < length($hebra); $i += 3) {
                my $codon = substr($hebra, $i, 3);
                $proteina .= $codigo{$codon} // 'X';
            }
            print {$out} ">${id}_Frame_${signo}${marco}\n";
            my $lineas = $proteina;
            $lineas =~ s/(.{1,60})/$1\n/g;
            print {$out} $lineas;
            my $stops = ($proteina =~ tr/*/*/);
            printf "  Marco %s%d: %d posiciones, %d stops\n",
                $signo, $marco, length($proteina), $stops;
        }
    }
}
close $out or die "Error al cerrar $salida: $!\n";
print scalar(@registros) * 6, " secuencias escritas en $salida\n";
