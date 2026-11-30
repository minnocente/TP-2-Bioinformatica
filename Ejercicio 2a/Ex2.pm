#!/usr/bin/env perl
use strict;
use warnings;
use File::Temp qw(tempfile);
use HTTP::Tiny;

# Uso: perl Ex2.pm <local|remoto|ambos> [entrada.fas] [salida]
#   local : usa BLAST+ instalado y la base swissprot local.
#           Base por defecto: ~/swissprot (se puede cambiar con la variable
#           de entorno BLAST_DB, ej: BLAST_DB=/ruta/swissprot perl Ex2.pm local)
#           Con BLAST_ORF=1 tambien en local se usa solo el ORF de cada marco.
#   remoto: BLAST remoto contra Swiss-Prot, requiere internet.
#           Para que sea rapido, de cada marco se envia solo su ORF mas
#           largo (de M hasta el primer stop); los marcos cuyo ORF tiene menos
#           de 30 aa no se envian (se anota en la salida).
#           Servidor (variable BLAST_SERVIDOR):
#             ebi  (por defecto): NCBI BLAST+ del EBI, base uniprotkb_swissprot.
#                  Suele tardar menos de un minuto por consulta.
#             ncbi: servicio BLAST del NCBI, base swissprot. Puede tardar
#                  horas cuando la cola del NCBI esta cargada.
#           BLAST_EMAIL: email.
#           Variable opcional:
#           BLAST_MAX_WAIT (segundos maximos de espera, por defecto 1800 = 30 min).
#           Envia todas las consultas juntas y las espera en paralelo.
#           Si una consulta falla o vence, se anota el error (y el id) en la salida.
#   ambos : corre los dos y escribe <salida>_local.out y <salida>_remoto.out


my $uso = "Uso: perl Ex2.pm <local|remoto|ambos> [entrada.fas] [salida]\n";
my $modo    = shift @ARGV // die $uso;
my $entrada = shift @ARGV // 'GJB2_6_marcos.fas';
my $salida  = shift @ARGV // 'blast.out';
die $uso unless $modo =~ /\A(?:local|remoto|ambos)\z/;
die $uso if @ARGV;

$| = 1;   # mostrar el avance en pantalla sin demoras
my $db_local = $ENV{BLAST_DB} // "$ENV{HOME}/swissprot";
my $URL = 'https://blast.ncbi.nlm.nih.gov/blast/Blast.cgi';
my $URL_EBI = 'https://www.ebi.ac.uk/Tools/services/rest/ncbiblast';
my $servidor = $ENV{BLAST_SERVIDOR} // 'ebi';
die "BLAST_SERVIDOR debe ser ebi o ncbi\n" unless $servidor =~ /\A(?:ebi|ncbi)\z/;
my $email = $ENV{BLAST_EMAIL} // $ENV{NCBI_EMAIL};
# El EBI bloquea los envios con emails inventados: se exige uno real.
die "Para BLAST remoto en el EBI definir BLAST_EMAIL con un email real, ej:\n"
  . "  BLAST_EMAIL=tu\@mail.com perl Ex2.pm $modo ...\n"
    if $modo ne 'local' && $servidor eq 'ebi' && !defined $email;
$email //= 'tp-bioinformatica@example.com';
my $max_wait = $ENV{BLAST_MAX_WAIT} // 1800;   # segundos (30 min)

my $MIN_ORF = 30;   # largo minimo (aa) de un ORF para enviarlo al servidor remoto

my @secuencias = leer_fasta($entrada);
print scalar(@secuencias), " secuencias leidas de $entrada\n";
my @locales = $ENV{BLAST_ORF} ? map { [ $_->[0], orf_mas_largo($_->[1]) ] } @secuencias
                              : @secuencias;

if ($modo eq 'local') {
    ejecutar(\@locales, \&blast_local, $salida);
} elsif ($modo eq 'remoto') {
    ejecutar_remoto(\@secuencias, $salida);
} else {
    ejecutar(\@locales, \&blast_local,  "${salida}_local.out");
    ejecutar_remoto(\@secuencias, "${salida}_remoto.out");
}

sub ejecutar {
    my ($seqs, $funcion, $archivo) = @_;
    open my $out, '>', $archivo or die "No se puede escribir $archivo: $!\n";
    my $n = 0;
    for my $s (@$seqs) {
        my ($enc, $sec) = @$s;
        $n++;
        print "[$n/", scalar(@$seqs), "] BLAST de $enc ...\n";
        my $reporte = $funcion->($enc, $sec);
        print {$out} "#" x 70, "\n# Consulta $n: $enc\n", "#" x 70, "\n";
        print {$out} $reporte, "\n";
    }
    close $out or die "Error al cerrar $archivo: $!\n";
    print "Resultado escrito en $archivo\n";
}

sub leer_fasta {
    my ($archivo) = @_;
    open my $fh, '<', $archivo or die "No se puede leer $archivo: $!\n";
    my (@seqs, $enc, $sec);
    while (my $l = <$fh>) {
        $l =~ s/\r?\n\z//;
        next if $l =~ /^\s*$/;
        if ($l =~ /^>(.*)/) {
            push @seqs, [$enc, $sec] if defined $enc;
            ($enc, $sec) = ($1, '');
        } else {
            $sec .= $l;
        }
    }
    push @seqs, [$enc, $sec] if defined $enc;
    close $fh;
    die "No se encontraron secuencias en $archivo\n" unless @seqs;
    return @seqs;
}

sub orf_mas_largo {
    # Tramo mas largo que empieza en M y termina antes de un stop (*).
    # Si ningun tramo tiene M, devuelve el tramo mas largo sin stops.
    my ($sec) = @_;
    my ($orf, $sin_stop) = ('', '');
    for my $tramo (split /\*/, $sec) {
        $sin_stop = $tramo if length($tramo) > length($sin_stop);
        $orf = $1 if $tramo =~ /(M.*)/ && length($1) > length($orf);
    }
    return length($orf) ? $orf : $sin_stop;
}

sub blast_local {
    my ($enc, $sec) = @_;
    my ($tmp, $nombre) = tempfile(SUFFIX => '.fas', UNLINK => 1);
    print {$tmp} ">$enc\n$sec\n";
    close $tmp;
    open my $p, '-|', 'blastp', '-db', $db_local, '-query', $nombre
        or die "No se pudo ejecutar blastp: $!\n";
    local $/;
    my $reporte = <$p>;
    close $p or die "blastp fallo para $enc (revisar la ruta de la base: $db_local)\n";
    return $reporte;
}

sub ejecutar_remoto {
    my ($seqs, $archivo) = @_;
    print "BLAST remoto en el servidor: $servidor\n";
    my @reporte = $servidor eq 'ebi' ? remoto_ebi($seqs) : remoto_ncbi($seqs);

    # Escritura en el orden original
    open my $out, '>', $archivo or die "No se puede escribir $archivo: $!\n";
    for my $i (0 .. $#$seqs) {
        my ($enc) = @{ $seqs->[$i] };
        print {$out} "#" x 70, "\n# Consulta ", $i + 1, ": $enc\n", "#" x 70, "\n";
        print {$out} $reporte[$i], "\n";
    }
    close $out or die "Error al cerrar $archivo: $!\n";
    print "Resultado escrito en $archivo\n";
}

sub orf_para_enviar {
    # Devuelve el ORF de la consulta, o undef (y el motivo) si es muy corto.
    my ($enc, $sec) = @_;
    my $q = orf_mas_largo($sec);
    return ($q, undef) if length($q) >= $MIN_ORF;
    return (undef, "No se envio: el ORF mas largo de $enc tiene " . length($q)
                 . " aa (minimo $MIN_ORF), no codifica una proteina.\n");
}

sub remoto_ebi {
    # Servicio REST del EBI: run -> status -> result/out (reporte de texto
    # igual al de blastp). Se envian todas y se esperan en paralelo.
    my ($seqs) = @_;
    my $http = HTTP::Tiny->new(agent => 'Ex2.pm/1.3', timeout => 120);
    my $total = scalar @$seqs;
    my (@job, @reporte);
    for my $i (0 .. $#$seqs) {
        my ($enc, $sec) = @{ $seqs->[$i] };
        my ($q, $motivo) = orf_para_enviar($enc, $sec);
        if (!defined $q) {
            $reporte[$i] = $motivo;
            printf "[%d/%d] %s: ORF de %d aa, no se envia\n", $i + 1, $total, $enc, length orf_mas_largo($sec);
            next;
        }
        my $r = $http->post_form("$URL_EBI/run", {
            email => $email, program => 'blastp', stype => 'protein',
            database => 'uniprotkb_swissprot', alignments => 50, scores => 50,
            exp => '10', title => $enc, sequence => ">${enc}_ORF\n$q",
        });
        if ($r->{success}) {
            ($job[$i] = $r->{content}) =~ s/\s+//g;
            printf "[%d/%d] %s enviado (ORF de %d aa): job %s\n", $i + 1, $total, $enc, length($q), $job[$i];
        } else {
            $reporte[$i] = "ERROR: no se pudo enviar $enc ($r->{status} $r->{reason}): $r->{content}\n";
            printf "[%d/%d] %s: ERROR al enviar\n", $i + 1, $total, $enc;
        }
        sleep 1;
    }

    my $inicio = time;
    while (grep { defined $job[$_] && !defined $reporte[$_] } 0 .. $#$seqs) {
        sleep 10;
        my $transcurrido = time - $inicio;
        my @linea;
        for my $i (0 .. $#$seqs) {
            next unless defined $job[$i] && !defined $reporte[$i];
            my ($enc) = @{ $seqs->[$i] };
            my $s = $http->get("$URL_EBI/status/$job[$i]");
            my $estado = $s->{success} ? ($s->{content} =~ /(\w+)/)[0] : 'SIN_RESPUESTA';
            if ($estado eq 'FINISHED') {
                my $res = $http->get("$URL_EBI/result/$job[$i]/out");
                $reporte[$i] = $res->{success} ? $res->{content}
                    : "ERROR: no se pudo bajar el resultado de $enc (job $job[$i])\n";
            } elsif ($estado =~ /\A(?:ERROR|FAILURE|NOT_FOUND)\z/) {
                $reporte[$i] = "ERROR: el EBI informo estado $estado para $enc (job $job[$i])\n";
            } elsif ($transcurrido >= $max_wait) {
                $reporte[$i] = "ERROR: se supero el tiempo maximo (${max_wait}s) para $enc "
                             . "(job $job[$i]). Ver: $URL_EBI/result/$job[$i]/out\n";
                $estado = 'VENCIDO';
            }
            push @linea, ($i + 1) . ":$estado";
        }
        my $listos = grep { defined } @reporte;
        print "   ${transcurrido}s - listos $listos/$total - @linea\n";
    }
    return @reporte;
}

sub remoto_ncbi {
    # Envia todas las consultas al NCBI y las espera en paralelo: el tiempo
    # total es el de la consulta mas lenta, no la suma de todas.
    my ($seqs) = @_;
    my $http = HTTP::Tiny->new(agent => 'Ex2.pm/1.3', timeout => 120);
    my $total = scalar @$seqs;
    my (@rid, @reporte);

    # 1) Envio (el NCBI pide al menos 10s entre pedidos)
    my $enviados = 0;
    for my $i (0 .. $#$seqs) {
        my ($enc, $sec) = @{ $seqs->[$i] };
        # Solo el ORF: el marco completo (~760 aa con stops) tarda muchisimo.
        my ($q, $motivo) = orf_para_enviar($enc, $sec);
        if (!defined $q) {
            $reporte[$i] = $motivo;
            printf "[%d/%d] %s: ORF de %d aa, no se envia\n", $i + 1, $total, $enc, length orf_mas_largo($sec);
            next;
        }
        sleep 10 if $enviados++;
        my $r = $http->post_form($URL, {
            CMD => 'Put', PROGRAM => 'blastp', DATABASE => 'swissprot',
            QUERY => ">${enc}_ORF\n$q", HITLIST_SIZE => 50, EXPECT => 10,
            TOOL => 'Ex2.pm', EMAIL => $email,
        });
        my ($rid) = $r->{success} ? $r->{content} =~ /^\s*RID = (\S+)/m : ();
        my ($rtoe) = $r->{success} ? $r->{content} =~ /^\s*RTOE = (\d+)/m : ();
        if (defined $rid) {
            $rid[$i] = $rid;
            printf "[%d/%d] %s enviado (ORF de %d aa): RID %s, espera estimada %ss\n",
                $i + 1, $total, $enc, length($q), $rid, $rtoe // '?';
        } else {
            $reporte[$i] = "ERROR: no se pudo enviar $enc ($r->{status} $r->{reason})\n";
            printf "[%d/%d] %s: ERROR al enviar\n", $i + 1, $total, $enc;
        }
    }

    # 2) Espera: cada RID se consulta como maximo una vez por minuto
    # (el RTOE del NCBI suele sobreestimar mucho, no se usa para esperar)
    my $inicio = time;
    while (grep { defined $rid[$_] && !defined $reporte[$_] } 0 .. $#$seqs) {
        sleep 60;
        my $transcurrido = time - $inicio;
        my @linea;
        for my $i (0 .. $#$seqs) {
            next unless defined $rid[$i] && !defined $reporte[$i];
            my ($enc) = @{ $seqs->[$i] };
            my $estado = estado_rid($http, $rid[$i]);
            if ($estado eq 'READY') {
                my $qs = $http->www_form_urlencode(
                    { CMD => 'Get', FORMAT_TYPE => 'Text', RID => $rid[$i] });
                my $res = $http->get("$URL?$qs");
                $reporte[$i] = $res->{success} ? $res->{content}
                    : "ERROR: no se pudo bajar el resultado de $enc (RID $rid[$i])\n";
            } elsif ($estado eq 'FAILED' || $estado eq 'UNKNOWN') {
                $reporte[$i] = "ERROR: el NCBI informo estado $estado para $enc (RID $rid[$i])\n";
            } elsif ($transcurrido >= $max_wait) {
                $reporte[$i] = "ERROR: se supero el tiempo maximo (${max_wait}s) para $enc "
                             . "(RID $rid[$i]). Ver: $URL?CMD=Get&RID=$rid[$i]\n";
                $estado = 'VENCIDO';
            }
            push @linea, ($i + 1) . ":$estado";
        }
        my $listos = grep { defined } @reporte;
        print "   ${transcurrido}s - listos $listos/$total - @linea\n";
    }

    return @reporte;
}

sub estado_rid {
    my ($http, $rid) = @_;
    my $qs = $http->www_form_urlencode(
        { CMD => 'Get', FORMAT_OBJECT => 'SearchInfo', RID => $rid });
    my $s = $http->get("$URL?$qs");
    return 'SIN_RESPUESTA' unless $s->{success};
    my $c = $s->{content};
    # El estado real esta en el bloque QBlastInfoBegin ... QBlastInfoEnd.
    return $1 if $c =~ /QBlastInfoBegin\s+Status=(\w+)/;
    return 'READY'   if $c =~ /\bStatus=READY\b/;
    return 'FAILED'  if $c =~ /\bStatus=FAILED\b/;
    return 'WAITING' if $c =~ /\bStatus=WAITING\b/;
    return 'UNKNOWN';
}
