"""Generate a complete profile and certify adaptive cardinal laws."""
from .adaptive_profile import adaptive_profile
from .verify_cardinal_law import summarize

def cardinal_law(model):
    o=dict(kind='cardinal_law',profile=adaptive_profile(model))
    o['summary']=summarize(o)
    return o
