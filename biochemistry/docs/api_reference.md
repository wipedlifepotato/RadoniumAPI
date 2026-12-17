# Biochemistry Module API Reference

## Core Models

### BiochemicalReaction

```python
class BiochemicalReaction(BaseModel):
    """Represents a biochemical reaction with substrates, products, and enzymes."""
    
    id: str
    source: SourceName
    name: str
    equation: str
    equation_direction: EquationDirection
    substrates: List[StoichiometricItem]
    products: List[StoichiometricItem]
    enzymes: List[EnzymeReference]
    reversible: bool
    equation_complete: bool
    usable_for_stoichiometry: bool
    limitations: List[str]
    provenance: List[Provenance]
```

#### Methods

- `get_participants()`: Get all reaction participants
- `get_metabolites()`: Get all metabolites in the reaction
- `is_balanced()`: Check if reaction is balanced
- `to_dict()`: Convert to dictionary representation

### PathwayRecord

```python
class PathwayRecord(BaseModel):
    """Represents a curated metabolic pathway."""
    
    id: str
    name: str
    source: SourceName
    description: str
    scope: str
    reactions: List[BiochemicalReaction]
    direction: PhysiologicalDirection
    metabolites: List[str]
    limitations: List[str]
    provenance: List[Provenance]
```

#### Methods

- `get_reactions()`: Get all reactions in the pathway
- `get_metabolites()`: Get all metabolites in the pathway
- `is_reversible()`: Check if pathway is reversible
- `to_dict()`: Convert to dictionary representation

### EnzymeRecord

```python
class EnzymeRecord(BaseModel):
    """Represents an enzyme with catalytic claims."""
    
    accession: str
    name: str
    organism: str
    ec_numbers: List[str]
    url: str
    catalytic_claims: List[CatalyticClaim]
    provenance: List[Provenance]
```

#### Methods

- `get_catalytic_reactions()`: Get all reactions catalyzed by this enzyme
- `has_ec_number()`: Check if enzyme has specific EC number
- `to_dict()`: Convert to dictionary representation

### IdentifiedCompound

```python
class IdentifiedCompound(BaseModel):
    """Represents a compound with structure identification."""
    
    query: str
    query_kind: str
    hits: List[CompoundHit]
    identified: bool
    limitations: List[str]
```

#### Methods

- `get_best_hit()`: Get the best matching compound
- `get_hits_by_source()`: Get hits filtered by source
- `to_dict()`: Convert to dictionary representation

## Database Adapters

### Base Adapter

```python
class SourceAdapter(BaseModel):
    """Base class for all source adapters."""
    
    name: Optional[str]
    base_url: str
    capabilities: FrozenSet[str]
    default_ttl: int
    enabled: bool
    
    def get(self, record_id: str) -> Dict[str, Any]:
        """Get record by ID."""
        
    def find(self, query: str) -> List[Dict[str, Any]]:
        """Find records matching query."""
        
    def supports(self, capability: str) -> bool:
        """Check if adapter supports capability."""
        
    def _circuit_open(self) -> bool:
        """Check if circuit breaker is open."""
        
    def _record_failure(self) -> None:
        """Record a failure for circuit breaker."""
        
    def _record_success(self) -> None:
        """Record a success for circuit breaker."""
```

### KEGG Adapter

```python
class KEGGAdapter(SourceAdapter):
    """Adapter for KEGG database."""
    
    def get_compound(self, compound_id: str) -> Dict[str, Any]:
        """Get compound by KEGG ID."""
        
    def get_reaction(self, reaction_id: str) -> Dict[str, Any]:
        """Get reaction by KEGG ID."""
        
    def get_pathway(self, pathway_id: str) -> Dict[str, Any]:
        """Get pathway by KEGG ID."""
        
    def find_compound(self, query: str) -> List[Dict[str, Any]]:
        """Find compounds matching query."""
        
    def list_pathways(self, organism_id: str) -> List[str]:
        """List pathways for organism."""
```

### Rhea Adapter

```python
class RheaAdapter(SourceAdapter):
    """Adapter for Rhea database."""
    
    def get_reaction(self, rhea_id: str) -> Dict[str, Any]:
        """Get reaction by Rhea ID."""
        
    def participants(self, rhea_id: str) -> List[Dict[str, Any]]:
        """Get reaction participants."""
        
    def find_reaction(self, query: str) -> List[Dict[str, Any]]:
        """Find reactions matching query."""
```

### UniProt Adapter

```python
class UniProtAdapter(SourceAdapter):
    """Adapter for UniProt database."""
    
    def get(self, accession: str) -> Dict[str, Any]:
        """Get protein by accession."""
        
    def search_by_ec(self, ec_number: str) -> List[Dict[str, Any]]:
        """Search proteins by EC number."""
        
    def search_by_name(self, name: str) -> List[Dict[str, Any]]:
        """Search proteins by name."""
```

### ChEBI Adapter

```python
class ChEBIAdapter(SourceAdapter):
    """Adapter for ChEBI database."""
    
    def get_compound(self, chebi_id: str) -> Dict[str, Any]:
        """Get compound by ChEBI ID."""
        
    def find_compound(self, query: str) -> List[Dict[str, Any]]:
        """Find compounds matching query."""
        
    def get_classification(self, chebi_id: str) -> Dict[str, Any]:
        """Get compound classification."""
```

## Pathway Analysis

### Pathway Discovery

```python
def find_pathways(
    compound: IdentifiedCompound,
    adapters: Dict[str, SourceAdapter],
    max_pathways: int = 10,
    max_reactions: int = 50
) -> Tuple[List[PathwayRecord], List[str]]:
    """Find pathways containing a compound."""
```

### Pathway Processing

```python
def pathway_reactions(
    pathway: PathwayRecord,
    adapters: Dict[str, SourceAdapter]
) -> List[BiochemicalReaction]:
    """Get reactions from a pathway."""
    
def pathway_direction(
    pathway: PathwayRecord,
    adapters: Dict[str, SourceAdapter]
) -> PhysiologicalDirection:
    """Determine physiological direction of pathway."""
    
def pathway_reachable(
    pathway: PathwayRecord,
    metabolite_id: str,
    adapters: Dict[str, SourceAdapter],
    max_depth: int = 5
) -> bool:
    """Check if metabolite is reachable in pathway."""
```

## Network Analysis

### Network Construction

```python
def build_network(
    pathways: List[PathwayRecord],
    adapters: Dict[str, SourceAdapter],
    max_reactions: int = 100,
    currency_metabolites: Optional[Set[str]] = None,
    mode: NetworkMode = NetworkMode.REFERENCE
) -> Network:
    """Build metabolic network from pathways."""
```

### Route Finding

```python
def find_routes(
    network: Network,
    source: str,
    target: str,
    max_length: int = 10,
    max_routes: int = 5
) -> RouteResult:
    """Find routes between metabolites."""
```

### Cycle Detection

```python
def find_cycles(
    network: Network,
    max_cycles: int = 10
) -> Tuple[List[Cycle], bool]:
    """Find cycles in network."""
```

## Reaction Balancing

### Basic Balancing

```python
def balance_reaction(
    reaction_id: str,
    adapters: Dict[str, SourceAdapter]
) -> BalanceReport:
    """Balance a biochemical reaction."""
```

### Balance Report

```python
class BalanceReport(BaseModel):
    """Result of reaction balancing."""
    
    reaction_id: str
    source: SourceName
    equation: str
    equation_complete: bool
    usable_for_stoichiometry: bool
    status: BalanceStatus
    element_balance: Optional[Dict[str, int]]
    charge_balance: Optional[int]
    participants: List[StoichiometricItem]
    limitations: List[str]
    provenance: List[Provenance]
```

## Organism-Specific Networks

### Network Service

```python
class OrganismNetworkService:
    """Service for building and querying organism-specific networks."""
    
    def __init__(self, store: Optional[OrganismStore] = None):
        """Initialize service."""
        
    def build(
        self,
        organism_id: str,
        adapters: Dict[str, SourceAdapter],
        max_pathways: int = 50,
        max_genes_per_pathway: int = 200,
        max_reactions: int = 500
    ) -> OrganismNetworkBuild:
        """Build organism-specific network."""
        
    def get_network(
        self,
        organism_id: str,
        adapters: Dict[str, SourceAdapter],
        evidence_level: Optional[str] = None,
        limit: Optional[int] = None
    ) -> Dict[str, Any]:
        """Get organism-specific network."""
        
    def quality(
        self,
        organism_id: str
    ) -> OrganismNetworkQuality:
        """Assess network quality."""
```

## Flux Balance Analysis

### FBA Models

```python
class FBAModel(BaseModel):
    """COBRA-ready model for FBA."""
    
    organism_id: str
    metabolites: List[FBAMetabolite]
    reactions: List[FBAReaction]
    objective: Optional[FBAObjective]

class FBAMetabolite(BaseModel):
    """Metabolite in FBA model."""
    
    id: str
    name: str
    compartment: str
    formula: Optional[str]
    charge: Optional[int]

class FBAReaction(BaseModel):
    """Reaction in FBA model."""
    
    id: str
    name: str
    metabolites: Dict[str, float]
    lower_bound: Optional[float]
    upper_bound: Optional[float]
    excluded: bool = False
    objective_coefficient: Optional[float] = 0.0
```

### FBA Service

```python
class FBAService:
    """Service for running FBA and FVA."""
    
    def __init__(self, organism_store: Optional[OrganismStore] = None):
        """Initialize service."""
        
    def validate(
        self,
        request: FBARequest
    ) -> FBAValidationResult:
        """Validate FBA model."""
        
    def run(
        self,
        request: FBARequest
    ) -> FBAResult:
        """Run FBA optimization."""
        
    def run_fva(
        self,
        model: FBAModel
    ) -> FVAResult:
        """Run flux variability analysis."""
```

### FBA Request and Results

```python
class FBARequest(BaseModel):
    """FBA optimization request."""
    
    organism_id: str
    objective: FBAObjective
    bounds: Optional[Dict[str, Dict[str, Any]]]
    fraction_of_optimum: Optional[float] = None

class FBAResult(BaseModel):
    """FBA optimization result."""
    
    status: SolverStatus
    objective_value: Optional[float]
    solve_time_seconds: float
    n_variables: int
    n_constraints: int
    fluxes: List[FBAFlux]
    limitations: List[str]

class FVAResult(BaseModel):
    """FVA result."""
    
    status: SolverStatus
    intervals: List[FVAInterval]
    limitations: List[str]
```

## Visualization

### Pathway Visualization

```python
def render_pathway_svg(
    pathway: PathwayRecord,
    width: int = 800,
    height: int = 600,
    show_details: bool = False
) -> str:
    """Render pathway as SVG."""
```

### Network Visualization

```python
def render_network_svg(
    network: Network,
    width: int = 800,
    height: int = 600,
    layout: str = "spring",
    node_size: int = 20,
    edge_width: int = 1
) -> str:
    """Render network as SVG."""
```

## Utility Functions

### Compound Identification

```python
def identify(
    query: str,
    adapters: Dict[str, SourceAdapter],
    query_kind: str = "name"
) -> IdentifiedCompound:
    """Identify compound by name, SMILES, or InChIKey."""
```

### Equation Parsing

```python
def parse_equation_detailed(
    equation: str
) -> EquationParseResult:
    """Parse biochemical equation with detailed information."""
```

### Element Counting

```python
def count_elements(
    formula: str
) -> Dict[str, int]:
    """Count elements in chemical formula."""
    
def count_charge(
    formula: str
) -> Optional[int]:
    """Count charge in chemical formula."""
```

## Error Handling

### Exceptions

```python
class BiochemistryError(Exception):
    """Base exception for biochemistry module."""
    
class SourceUnavailable(BiochemistryError):
    """Raised when data source is unavailable."""
    
class ValidationError(BiochemistryError):
    """Raised when validation fails."""
    
class OptimizationError(BiochemistryError):
    """Raised when optimization fails."""
```

### Error Codes

| Code | Description |
|------|-------------|
| E001 | Compound not found |
| E002 | Reaction not found |
| E003 | Pathway not found |
| E004 | Invalid equation |
| E005 | Insufficient data |
| E006 | Network error |
| E007 | Optimization failed |
| E008 | Validation failed |

## Configuration

### Environment Variables

| Variable | Description | Default |
|----------|-------------|---------|
| `BIOCHEM_OFFLINE` | Disable online sources | `0` |
| `BIOCHEM_SOURCES` | Comma-separated list of enabled sources | All |
| `BIOCHEM_CACHE_TTL` | Cache TTL in seconds | `86400` |
| `BIOCHEM_MAX_RETRIES` | Maximum retry attempts | `3` |
| `BIOCHEM_TIMEOUT` | Request timeout in seconds | `30` |

### Configuration File

```python
# biochemistry_config.yaml
sources:
  KEGG:
    enabled: true
    base_url: "https://rest.kegg.jp"
    timeout: 30
    max_retries: 3
  Rhea:
    enabled: true
    base_url: "https://www.ebi.ac.uk/rhea/rest"
    timeout: 30
    max_retries: 3
  UniProt:
    enabled: true
    base_url: "https://rest.uniprot.org"
    timeout: 30
    max_retries: 3
  ChEBI:
    enabled: true
    base_url: "https://www.ebi.ac.uk/chebi/searchId"
    timeout: 30
    max_retries: 3

cache:
  enabled: true
  ttl: 86400
  max_size: 1000

network:
  max_reactions: 1000
  max_pathways: 100
  currency_metabolites:
    - "C00001"  # H2O
    - "C00002"  # ATP
    - "C00008"  # ADP
    - "C00009"  # phosphate
    - "C00013"  # diph

fba:
  solver: "highs"
  tolerance: 1e-9
  time_limit: 300
```

## Performance Tips

### Optimization Strategies

1. **Caching**: Enable caching to avoid repeated API calls
2. **Batch Processing**: Process multiple compounds/reactions together
3. **Lazy Loading**: Load data only when needed
4. **Parallel Processing**: Use parallel processing for independent tasks

### Memory Management

1. **Limit Network Size**: Set reasonable limits on network size
2. **Clean Up**: Clean up unused objects
3. **Use Generators**: Use generators for large datasets
4. **Monitor Memory**: Monitor memory usage during large analyses

### Debugging

1. **Verbose Logging**: Enable verbose logging for debugging
2. **Check Circuit Breakers**: Check if circuit breakers are open
3. **Validate Input**: Validate input data before processing
4. **Monitor Performance**: Monitor performance metrics

## Examples

### Basic Pathway Analysis

```python
from biochemistry import identify, find_pathways
from biochemistry.databases import ADAPTERS

# Identify glucose
compound = identify("glucose", ADAPTERS)

# Find pathways
pathways, limitations = find_pathways(
    compound, 
    ADAPTERS, 
    max_pathways=5
)

# Analyze pathways
for pathway in pathways:
    print(f"Pathway: {pathway.name}")
    print(f"Reactions: {len(pathway.reactions)}")
    print(f"Direction: {pathway.direction}")
```

### Network Construction

```python
from biochemistry import build_network, find_routes
from biochemistry.pathways import find_pathways

# Build network
compound = identify("glucose", ADAPTERS)
pathways, _ = find_pathways(compound, ADAPTERS, max_pathways=3)
network = build_network(pathways, ADAPTERS, max_reactions=50)

# Find routes
routes = find_routes(
    network,
    source="C00001",
    target="C00031",
    max_length=5
)

print(f"Found {len(routes.routes)} routes")
```

### FBA Analysis

```python
from biochemistry.fba import FBARequest, FBAService

# Create request
request = FBARequest(
    organism_id="hsa",
    objective={
        "direction": "maximize",
        "terms": [{"reaction_id": "R00001", "coefficient": 1.0}]
    }
)

# Run FBA
service = FBAService()
result = service.run(request)

print(f"Status: {result.status}")
print(f"Objective: {result.objective_value}")
```