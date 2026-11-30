#!/usr/bin/env perl
use strict;
use warnings;
use File::Path qw(make_path);
use File::Basename qw(basename);
use Cwd qw(abs_path);

# Ejercicio 5: analisis con EMBOSS.
#   1. getorf       -> ORFs del mRNA (nucleotidos) traducidos a proteina
#   2. prosextract  -> prepara la base PROSITE (prosite.dat) para EMBOSS
#   3. patmatmotifs -> busca dominios/motivos PROSITE en las proteinas
#
# Uso: perl Ex5.pm <entrada.fas> [prefijo_salida] [--prot]
#   <entrada.fas>  mRNA en FASTA (modo por defecto) o, con --prot, un FASTA con
#                  una o mas secuencias de aminoacidos (se saltea getorf).
#   Ej: perl Ex5.pm GJB2_mRNA.fas GJB2          (nucleotidos -> getorf -> PROSITE)
#       perl Ex5.pm GJB2_cx26_226aa.fas cx26 --prot
#
# Salidas: <prefijo>_orfs.fas      (si hubo getorf)
#          <prefijo>_dominios.txt  (resultado de patmatmotifs)
#
# Variables opcionales:
#   PROSITE_DAT  ruta a prosite.dat (por defecto ./prosite_data/prosite.dat;
#                si no existe se descarga de ftp.expasy.org)
#   MIN_ORF      tamano minimo de ORF en aminoacidos para getorf (def. 30)

my $uso  = "Uso: perl Ex5.pm <entrada.fas> [prefijo_salida] [--prot]\n";
my $prot = grep { $_ eq '--prot' } @ARGV;
my @args = grep { $_ ne '--prot' } @ARGV;
die $uso unless @args == 1 || @args == 2;
my ($entrada, $prefijo) = @args;
die "No existe el archivo $entrada\n" unless -f $entrada;
($prefijo //= basename($entrada)) =~ s/\.\w+$//;
my $min_orf = $ENV{MIN_ORF} || 30;

for my $prog (qw(getorf prosextract patmatmotifs)) {
    die "Falta el programa EMBOSS '$prog' (sudo apt install emboss)\n"
        unless grep { -x "$_/$prog" } split /:/, $ENV{PATH};
}

# ---------- 1. Base PROSITE para EMBOSS ----------
my $datadir = abs_path('.') . '/prosite_data';
my $dat     = $ENV{PROSITE_DAT} || "$datadir/prosite.dat";
make_path("$datadir/PROSITE");
unless (-s $dat) {
    print "==> Descargando prosite.dat y prosite.doc ...\n";
    for my $f (qw(prosite.dat prosite.doc)) {
        run("curl -sf -o '$datadir/$f' https://ftp.expasy.org/databases/prosite/$f");
    }
    $dat = "$datadir/prosite.dat";
}
(my $dir_dat = $dat) =~ s{/[^/]+$}{};
$ENV{EMBOSS_DATA} = $datadir;    # prosextract escribe y patmatmotifs lee $EMBOSS_DATA/PROSITE/
unless (-s "$datadir/PROSITE/prosite.lines") {
    print "==> Ejecutando prosextract sobre $dir_dat ...\n";
    run("prosextract -prositedir '$dir_dat' -auto");
}

# ---------- 2. ORFs -> proteinas ----------
my $proteinas = $entrada;
if (!$prot) {
    $proteinas = "${prefijo}_orfs.fas";
    print "==> getorf: ORFs >= $min_orf aa (de stop a stop = -find 1: de ATG a stop)\n";
    run("getorf -sequence '$entrada' -outseq '$proteinas' -minsize " . ($min_orf * 3)
        . " -find 1 -auto");
    my $n = () = do { open my $f, '<', $proteinas or die $!; grep { /^>/ } <$f> };
    print "    $n ORFs traducidos -> $proteinas\n";
    die "getorf no encontro ORFs\n" unless $n;
}

# ---------- 3. Dominios PROSITE ----------
# patmatmotifs se corre una vez por secuencia (con varias secuencias en un
# mismo archivo, el reporte EMBOSS de esta version solo conserva la ultima) y
# los reportes se concatenan en un unico archivo de salida.
my $salida = "${prefijo}_dominios.txt";
print "==> patmatmotifs sobre cada secuencia de $proteinas
";
my @seqs = leer_fasta($proteinas);
open my $out, '>', $salida or die "No se puede escribir $salida: $!\n";
my $tmp_in  = "$prefijo.tmp_seq.fas";
my $tmp_out = "$prefijo.tmp_rep.txt";
for my $s (@seqs) {
    open my $t, '>', $tmp_in or die $!;
    print {$t} ">$s->[0]\n$s->[1]\n";
    close $t;
    run("patmatmotifs -sequence '$tmp_in' -outfile '$tmp_out' -full Y -auto");
    open my $r, '<', $tmp_out or die $!;
    print {$out} "### ", $s->[0], "\n", <$r>, "\n";
    close $r;
}
close $out;
unlink $tmp_in, $tmp_out;

# ---------- 4. Resumen por pantalla ----------
open my $in, '<', $salida or die "No se puede leer $salida: $!\n";
my ($seq, $hits, @res) = ('', 0);
while (<$in>) {
    $seq = $1 if /^# Sequence:\s+(\S+)/;
    if (/^Start = position (\d+) of sequence/) { push @res, [$seq, $1] }
    if (/^End = position (\d+)/)               { $res[-1][2] = $1 }
    if (/^Motif = (\S+)/)                      { $res[-1][3] = $1; $hits++ }
}
close $in;
print "==> $hits motivo(s) encontrado(s):\n";
printf "    %-45s %-14s %s-%s\n", $_->[0], $_->[3], $_->[1], $_->[2] for @res;
print "==> Resultado completo en $salida\n";

sub leer_fasta {
    my ($archivo) = @_;
    open my $f, '<', $archivo or die "No se puede leer $archivo: $!\n";
    my (@lista, $actual);
    while (my $l = <$f>) {
        chomp $l; $l =~ s/\r$//;
        if ($l =~ /^>(.*)/) { $actual = [$1, '']; push @lista, $actual }
        elsif ($actual)     { $l =~ s/\s+//g; $actual->[1] .= $l }
    }
    close $f;
    return @lista;
}

sub run {
    my ($cmd) = @_;
    system($cmd) == 0 or die "Error al ejecutar: $cmd\n";
}
