"""
Examples of biochemistry module usage.

This module demonstrates how to use the biochemistry package for
various biochemical analysis tasks.
"""

from biochemistry.structures import identify
from biochemistry.pathways import find_pathways
from biochemistry.network import build_network, find_routes, find_cycles
from biochemistry.balance import balance_reaction
from biochemistry.organism_network import OrganismNetworkService
from biochemistry.fba import FBARequest, FBAService
from biochemistry.databases import ADAPTERS
from biochemistry.models import SourceName


def example_compound_identification():
    """
    Example: Identify a compound and find pathways containing it.
    
    This demonstrates basic compound identification and pathway discovery.
    """
    print("=== Compound Identification Example ===")
    
    # Identify glucose by name
    compound = identify("glucose", ADAPTERS)
    print(f"Query: {compound.query}")
    print(f"Query kind: {compound.query_kind}")
    print(f"Identified: {compound.identified}")
    print(f"Number of hits: {len(compound.hits)}")
    
    if compound.hits:
        print("\nTop hits:")
        for hit in compound.hits[:3]:
            print(f"  - {hit.name} ({hit.source.value})")
    
    # Find pathways containing glucose
    pathways, limitations = find_pathways(
        compound, 
        ADAPTERS, 
        max_pathways=3, 
        max_reactions=5
    )
    
    print(f"\nFound {len(pathways)} pathways:")
    for pathway in pathways:
        print(f"  - {pathway.name} ({pathway.source.value})")
        print(f"    Reactions: {len(pathway.reactions)}")
        print(f"    Direction: {pathway.direction.value}")
    
    if limitations:
        print("\nLimitations:")
        for lim in limitations:
            print(f"  - {lim}")
    
    return compound, pathways


def example_reaction_balancing():
    """
    Example: Balance a biochemical reaction.
    
    This demonstrates reaction balancing with element and charge verification.
    """
    print("\n=== Reaction Balancing Example ===")
    
    # Balance a simple reaction: glucose phosphorylation
    reaction_id = "C00001"  # H2O - let's try a different reaction
    print(f"Balancing reaction: {reaction_id}")
    
    report = balance_reaction(reaction_id, ADAPTERS)
    
    print(f"\nReaction: {report.reaction_id}")
    print(f"Source: {report.source.value}")
    print(f"Equation: {report.equation}")
    print(f"Equation complete: {report.equation_complete}")
    print(f"Usable for stoichiometry: {report.usable_for_stoichiometry}")
    
    print(f"\nElement balance: {report.element_status.value}")
    if report.element_balance:
        print("Element contributions:")
        for element, balance in report.element_balance.items():
            print(f"  {element}: {balance}")
    
    print(f"\nCharge balance: {report.charge_status.value}")
    if report.charge_balance is not None:
        print(f"Total charge: {report.charge_balance}")
    
    print(f"\nOverall status: {report.status.value}")
    
    if report.participants:
        print("\nParticipants:")
        for participant in report.participants[:3]:  # Show first 3 participants
            print(f"  - {participant.compound_id} ({participant.role.value})")
            print(f    Coefficient: {participant.coefficient}")
    
    if report.limitations:
        print("\nLimitations:")
        for lim in report.limitations:
            print(f"  - {lim}")
    
    return report


def example_network_analysis():
    """
    Example: Build and analyze a metabolic network.
    
    This demonstrates network construction, route finding, and cycle detection.
    """
    print("\n=== Network Analysis Example ===")
    
    # Get pathways for glucose
    compound = identify("glucose", ADAPTERS)
    pathways, _ = find_pathways(
        compound, 
        ADAPTERS, 
        max_pathways=2, 
        max_reactions=10
    )
    
    # Build network from pathways
    network = build_network(
        pathways, 
        ADAPTERS, 
        max_reactions=15
    )
    
    print(f"Network built:")
    print(f"  Reactions: {len(network.reactions)}")
    print(f"  Metabolites: {len([n for n in network.graph.nodes if n.startswith('m:')])}")
    print(f"  Edges: {network.graph.number_of_edges()}")
    print(f"  Mode: {network.mode.value}")
    
    # Find routes from water to glucose
    try:
        routes = find_routes(
            network,
            source="C00001",  # H2O
            target="C00031",  # Glucose
            max_length=5,
            max_routes=3
        )
        
        print(f"\nFound {len(routes.routes)} routes from H2O to glucose:")
        for i, route in enumerate(routes.routes, 1):
            print(f"\nRoute {i}:")
            print(f"  Metabolites: {len(route.metabolites)}")
            print(f"  Reactions: {len(route.reactions)}")
            print(f"  Quality: {route.quality.reaction_count} reactions")
            
            if route.steps:
                print("  Steps:")
                for step in route.steps[:2]:  # Show first 2 steps
                    print(f"    {step.source_metabolite} -> {step.target_metabolite}")
                    print(f"    Reaction: {step.reaction_id}")
    except Exception as e:
        print(f"Route finding failed: {e}")
    
    # Find cycles
    try:
        cycles, truncated = find_cycles(network, max_cycles=5)
        print(f"\nFound {len(cycles)} cycles:")
        for cycle in cycles:
            print(f"  Metabolites: {len(cycle.metabolites)}")
            print(f"  Reactions: {len(cycle.reactions)}")
    except Exception as e:
        print(f"Cycle detection failed: {e}")
    
    return network


def example_organism_analysis():
    """
    Example: Build and analyze an organism-specific network.
    
    This demonstrates organism-specific network building and quality assessment.
    """
    print("\n=== Organism Analysis Example ===")
    
    # Create service
    service = OrganismNetworkService(store=None)  # In-memory store
    
    try:
        # Build human metabolic network
        print("Building human metabolic network...")
        build = service.build(
            "hsa",  # Human
            ADAPTERS,
            max_pathways=10,
            max_genes_per_pathway=100,
            max_reactions=200
        )
        
        print(f"Build completed: {build['status']}")
        print(f"Version: {build['version']}")
        print(f"Reactions: {build['counts']['reactions']}")
        print(f"Compounds: {build['counts']['compounds']}")
        print(f"Proteins: {build['counts']['proteins']}")
        
        # Get network with filters
        network = service.get_network(
            "hsa",
            ADAPTERS,
            evidence_level="EXPERIMENTALLY_CONFIRMED",
            limit=10
        )
        
        print(f"\nNetwork with filtered evidence:")
        print(f"Reactions: {len(network['reactions'])}")
        
        # Assess network quality
        quality = service.quality("hsa")
        print(f"\nNetwork quality:")
        print(f"Reaction count: {quality['reaction_count']}")
        print(f"Metabolite count: {quality['metabolite_count']}")
        print("Association status counts:")
        for status, count in quality['association_status_counts'].items():
            print(f"  {status}: {count}")
        
        if quality['limitations']:
            print("\nLimitations:")
            for lim in quality['limitations']:
                print(f"  - {lim}")
    
    except Exception as e:
        print(f"Organism analysis failed: {e}")
        print("Note: This requires a persistent store for full functionality")


def example_fba():
    """
    Example: Perform flux balance analysis.
    
    This demonstrates FBA model building and optimization.
    """
    print("\n=== Flux Balance Analysis Example ===")
    
    # Create FBA service
    service = FBAService()
    
    # Create request for human metabolism
    request = FBARequest(
        organism_id="hsa",
        objective={
            "direction": "maximize",
            "terms": [
                {"reaction_id": "R00001", "coefficient": 1.0}
            ]
        },
        fraction_of_optimum=0.9
    )
    
    try:
        # Validate model
        validation = service.validate(request)
        print(f"Model validation: {validation.valid}")
        print(f"Can run FBA: {validation.can_run_fba}")
        
        if validation.issues:
            print("\nValidation issues:")
            for issue in validation.issues:
                print(f"  {issue.severity}: {issue.message}")
        
        # Run FBA
        result = service.run(request)
        print(f"\nFBA Results:")
        print(f"Status: {result.status.value}")
        print(f"Objective value: {result.objective_value}")
        print(f"Solve time: {result.solve_time_seconds:.3f}s")
        print(f"Variables: {result.n_variables}")
        print(f"Constraints: {result.n_constraints}")
        
        if result.fluxes:
            print("\nSample fluxes:")
            for flux in result.fluxes[:5]:
                print(f"  {flux.reaction_id}: {flux.flux:.3f}")
        
        if result.limitations:
            print("\nLimitations:")
            for lim in result.limitations:
                print(f"  - {lim}")
    
    except Exception as e:
        print(f"FBA failed: {e}")
        print("Note: This requires a complete organism network with bounds")


def run_all_examples():
    """
    Run all examples sequentially.
    """
    print("Running Biochemistry Module Examples")
    print("=" * 50)
    
    try:
        # Run examples
        example_compound_identification()
        example_reaction_balancing()
        example_network_analysis()
        example_organism_analysis()
        example_fba()
        
        print("\n" + "=" * 50)
        print("All examples completed successfully!")
        
    except Exception as e:
        print(f"\nError running examples: {e}")
        import traceback
        traceback.print_exc()


if __name__ == "__main__":
    run_all_examples()