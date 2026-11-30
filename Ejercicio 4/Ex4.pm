#!/usr/bin/env perl
use strict;
use warnings;
use HTTP::Tiny;

# Ejercicio 4: parseo de un reporte BLAST (salida de Ex2.pm).
# Lista los hits cuya descripcion contiene un Pattern (sin distinguir
# mayusculas/minusculas) y, con --fasta, baja la secuencia completa de cada
# hit en formato FASTA (punto extra).
#
# Uso: perl Ex4.pm <reporte_blast> "<pattern>" [prefijo_salida] [--fasta]
#   Ej: perl Ex4.pm blast_local.out "Mus musculus" --fasta
#
# Soporta los dos formatos generados en el Ej. 2:
#   local  (BLAST+ swissprot): >Q00977.1 RecName: Full=... [Mus musculus]
#   remoto (EBI)             : >SP:Q00977 CXB2_MOUSE ... OS=Mus musculus OX=10090
#
# Punto extra: usa Bio::DB::GenBank (BioPerl) si esta instalado
# (sudo apt install bioperl); si no, descarga los FASTA directamente de
# NCBI E-utilities (efetch, base protein) con HTTP::Tiny.

my $uso = "Uso: perl Ex4.pm <reporte_blast> \"<pattern>\" [prefijo_salida] [--fasta]\n";
my $fasta = grep { $_ eq '--fasta' } @ARGV;
my @args  = grep { $_ ne '--fasta' } @ARGV;
die $uso unless @args == 2 || @args == 3;
my ($reporte, $pattern, $prefijo) = @args;
die "El pattern no puede estar vacio.\n" unless $pattern =~ /\S/;
die "No existe el archivo $reporte\n" unless -f $reporte;
unless (defined $prefijo) {
    (my $nombre = $pattern) =~ s/\W+/_/g;
    $nombre =~ s/^_+|_+$//g;
    $prefijo = "hits_$nombre";
}
$| = 1;

# ---------- 1. Parseo del reporte ----------
my @hits = parsear_blast($reporte);
print scalar(@hits), " hits leidos de $reporte\n";

# ---------- 2. Filtrado por pattern ----------
my @coinciden = grep { $_->{desc} =~ /\Q$pattern\E/i } @hits;

# ---------- 3. Salida ----------
my $txt = "$prefijo.txt";
open my $out, '>', $txt or die "No se puede escribir $txt: $!\n";
my $enc = sprintf "Reporte: %s\nPattern: \"%s\"\nHits que coinciden: %d de %d\n\n",
                  $reporte, $pattern, scalar(@coinciden), scalar(@hits);
print $enc;
print {$out} $enc;

my %unicos;   # accession -> primer hit (el mismo hit aparece en varios marcos)
my @orden;
if (@coinciden) {
    my $fmt = "%-28s %-12s %8s %10s  %s\n";
    my $cab = sprintf $fmt, 'Consulta', 'Accession', 'Score', 'E-value', 'Descripcion';
    print $cab;  print {$out} $cab;
    for my $h (@coinciden) {
        my $linea = sprintf $fmt, $h->{query}, $h->{acc}, $h->{score}, $h->{evalue}, $h->{desc};
        print $linea;  print {$out} $linea;
        push @orden, $h->{acc} unless $unicos{$h->{acc}}++;
    }
    my $res = "\nAccessions unicos (" . scalar(@orden) . "): @orden\n";
    print $res;  print {$out} $res;
} else {
    my $msg = "No se encontraron hits con el pattern \"$pattern\".\n";
    print $msg;  print {$out} $msg;
}
close $out or die "Error al cerrar $txt: $!\n";
print "Lista escrita en $txt\n";

# ---------- 4. Punto extra: secuencias completas en FASTA ----------
if ($fasta && @orden) {
    my $fas = "$prefijo.fasta";
    my ($ok, $fallos, $metodo) = bajar_fasta(\@orden, $fas);
    print "Metodo: $metodo\n";
    print "$ok secuencias escritas en $fas\n";
    print "No se pudieron obtener: @$fallos\n" if @$fallos;
}

# ====================================================================

sub parsear_blast {
    my ($archivo) = @_;
    open my $in, '<', $archivo or die "No se puede leer $archivo: $!\n";
    my (@lista, $query, $actual, $en_desc);
    while (my $l = <$in>) {
        chomp $l;
        $l =~ s/\r$//;
        if ($l =~ /^Query=\s*(\S+)/) {
            $query = $1;
            $actual = undef;  $en_desc = 0;
        } elsif ($l =~ /^>(.*)/) {
            # Comienza un hit nuevo: la descripcion sigue hasta "Length="
            $actual = { query => $query // '?', desc => $1, score => '-', evalue => '-' };
            push @lista, $actual;
            $en_desc = 1;
        } elsif ($en_desc) {
            if ($l =~ /^Length\s*=/) {
                $en_desc = 0;
                terminar_hit($actual);
            } else {
                $actual->{desc} .= " $l";
            }
        } elsif ($actual && $actual->{score} eq '-'
                 && $l =~ /^\s*Score\s*=\s*([\d.e+-]+)\s*bits.*?Expect(?:\(\d+\))?\s*=\s*([\d.e+-]+)/) {
            # Solo el primer HSP (el mejor) de cada hit
            ($actual->{score}, $actual->{evalue}) = ($1, $2);
        }
    }
    close $in;
    terminar_hit($actual) if $en_desc;
    return map { separar_deflines($_) } @lista;
}

# BLAST+ agrupa en un solo hit las secuencias identicas y concatena sus
# descripciones: "...[Rattus norvegicus] P28230.3 RecName: ...[Mus musculus]".
# Se separa cada descripcion en un hit propio (con el mismo score/E-value).
sub separar_deflines {
    my ($h) = @_;
    my @partes = split /(?<=\])\s+(?=[A-Z0-9_]+\.\d+\s)/, "$h->{acc} $h->{desc}";
    return map {
        my ($acc, $desc) = split / /, $_, 2;
        +{ %$h, acc => $acc, desc => $desc // "" }
    } @partes;
}

sub terminar_hit {
    my ($h) = @_;
    $h->{desc} =~ s/\s+/ /g;
    $h->{desc} =~ s/^\s+|\s+$//g;
    # El primer token es el identificador: Q00977.1 o SP:Q00977
    my ($id, $resto) = split / /, $h->{desc}, 2;
    $id =~ s/^(?:SP|TR|sp|tr)[:|]//;
    $id =~ s/\|.*$//;
    $h->{acc}  = $id;
    $h->{desc} = $resto // '';
}

sub bajar_fasta {
    my ($accs, $archivo) = @_;
    my (@fallos, $ok);
    if (eval { require Bio::DB::GenBank; require Bio::SeqIO; 1 }) {
        my $db  = Bio::DB::GenBank->new(-format => 'Fasta');
        my $sal = Bio::SeqIO->new(-file => ">$archivo", -format => 'fasta');
        for my $acc (@$accs) {
            print "Descargando $acc (Bio::DB::GenBank) ...\n";
            my $seq = eval { $db->get_Seq_by_acc($acc) };
            if ($seq) { $sal->write_seq($seq); $ok++ } else { push @fallos, $acc }
        }
        $sal->close;
        return ($ok // 0, \@fallos, 'Bio::DB::GenBank (BioPerl)');
    }
    # Respaldo sin BioPerl: NCBI E-utilities
    my $http = HTTP::Tiny->new(timeout => 60);
    my $url  = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi';
    open my $out, '>', $archivo or die "No se puede escribir $archivo: $!\n";
    for my $acc (@$accs) {
        print "Descargando $acc (NCBI efetch) ...\n";
        my $r = $http->get("$url?db=protein&id=$acc&rettype=fasta&retmode=text");
        if ($r->{success} && $r->{content} =~ /^>/) {
            print {$out} $r->{content};
            print {$out} "\n" unless $r->{content} =~ /\n\z/;
            $ok++;
        } else {
            push @fallos, $acc;
        }
        select(undef, undef, undef, 0.4);   # limite de NCBI: 3 pedidos/seg
    }
    close $out or die "Error al cerrar $archivo: $!\n";
    return ($ok // 0, \@fallos, 'NCBI E-utilities efetch (HTTP::Tiny; BioPerl no instalado)');
}
