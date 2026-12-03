# Run against a built Perl GO-TermFinder 0.90 with its blib directories on
# PERL5LIB. The inputs are the shared OBO, GAF, and simulation cases.
use strict;
use warnings;
use JSON::PP;
use GO::TermFinder;
use GO::AnnotationProvider::AnnotationParser;
use GO::OntologyProvider::OboParser;

my ($obo, $gaf, $cases_file) = @ARGV;
open my $cases_handle, '<', $cases_file or die "Cannot read $cases_file: $!";
my $cases = decode_json(do { local $/; <$cases_handle> });
my $ontology = GO::OntologyProvider::OboParser->new(ontologyFile => $obo, aspect => 'P');
my $annotations = GO::AnnotationProvider::AnnotationParser->new(annotationFile => $gaf);
local $GO::TermFinder::WARNINGS = 0;

my %keys = (
    p_value => 'PVALUE', corrected_p_value => 'CORRECTED_PVALUE',
    query_count => 'NUM_ANNOTATIONS', background_count => 'TOTAL_NUM_ANNOTATIONS',
    annotated_genes => 'ANNOTATED_GENES', num_observations => 'NUM_OBSERVATIONS',
    fdr_observations => 'FDR_OBSERVATIONS', fdr_rate => 'FDR_RATE',
    expected_false_positives => 'EXPECTED_FALSE_POSITIVES',
);
my %output;
for my $case (@{$cases}) {
    my %options;
    $options{population} = $case->{population} if exists $case->{population};
    my $finder = GO::TermFinder->new(ontologyProvider => $ontology, annotationProvider => $annotations,
                                     aspect => 'P', %options);
    my $draws = $case->{draws};
    my $draw_count = 0;
    no warnings 'redefine';
    local *GO::TermFinder::__listOfRandomGenes = sub {
        my (undef, $pool, $size) = @_;
        my $draw = $draws->[$draw_count++ % @{$draws}];
        die "Invalid fixture draw size" unless @{$draw} == $size;
        my %allowed = map { $_ => 1 } @{$pool};
        die "Fixture draw contains unknown or repeated IDs" if grep { !$allowed{$_}-- } @{$draw};
        return [@{$draw}];
    };
    my @results = $finder->findTerms(genes => $case->{genes}, correction => $case->{correction},
                                     calculateFDR => $case->{calculate_fdr});
    $output{$case->{name}} = {
        draws => $draw_count,
        discarded_genes => [$finder->discardedGenes],
        results => [map {
            my $row = $_;
            {go_id => $row->{NODE}->goid, term => $row->{NODE}->term,
             map { $_ => $row->{$keys{$_}} } keys %keys}
        } @results],
    };
}
print JSON::PP->new->canonical->pretty->encode(\%output);
