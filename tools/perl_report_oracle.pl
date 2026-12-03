# Run with the built Perl 0.90 modules on PERL5LIB.
use strict;
use warnings;
use JSON::PP;
use GO::Node;
use GO::TermFinderReport::Text;

my ($fixture) = @ARGV;
open my $input, '<', $fixture or die "Cannot read $fixture: $!";
my $data = decode_json(do { local $/; <$input> });
my %output;

for my $case (@{$data->{cases}}) {
    my @results = map {
        my $row = $data->{results}{$_};
        {
            NODE => GO::Node->new(goid => $row->{go_id}, term => $row->{term}),
            PVALUE => $row->{p_value}, CORRECTED_PVALUE => $row->{corrected_p_value},
            NUM_ANNOTATIONS => $row->{query_count}, TOTAL_NUM_ANNOTATIONS => $row->{background_count},
            ANNOTATED_GENES => $row->{annotated_genes}, NUM_OBSERVATIONS => $row->{num_observations},
            FDR_RATE => $row->{fdr_rate}, EXPECTED_FALSE_POSITIVES => $row->{expected_false_positives},
        }
    } @{$case->{results}};
    for my $format ('text', 'tsv') {
        my $text = '';
        open my $stream, '>', \$text or die "Cannot open scalar output: $!";
        my $count = GO::TermFinderReport::Text->new->print(
            pvalues => \@results, numGenes => $data->{query_size},
            totalNum => $data->{background_size}, cutoff => $case->{cutoff},
            fh => $stream, table => $format eq 'tsv',
        );
        close $stream or die "Cannot close scalar output: $!";
        $output{$case->{name}}{$format} = {text => $text, count => $count};
    }
}

print JSON::PP->new->canonical->pretty->encode(\%output);
