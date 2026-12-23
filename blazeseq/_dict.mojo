"""Borrowed lookups for string dictionaries."""


@inline(.always)
def _lookup(index: Dict[String, Int], key: StringSpan) -> Optional[Int]:
    """Use Mojo 1.3's StringDict lookup path with the actual Dict's hasher.

    Keep the private dependency here until Dict accepts borrowed string keys.
    Stored keys own their bytes. Neither the predicate nor the query escapes.
    """
    try:
        return index._find_ref_matching(
            index.hasher().hash(key),
            lambda stored {imm key}: stored == key,
        )
    except:
        return None
