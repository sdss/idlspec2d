from sdss_semaphore.targeting import TargetingFlags, SDSS6_TargetingFlags
import re

def get_TargetingFlags_meta(survey, *kwrds, **args):
    #if need sdss6, pass survey=sdss6 or sdss-vi or sdssvi (case insensitive)
    if survey.lower in ['sdss6', 'sdss-vi', 'sdssvi']:
        tfs = SDSS6_TargetingFlags(**args)
    else:
        tfs = TargetingFlags(**args)
    sem_opts = {}
    try:
        survey = tfs.survey
        sem_opts['survey'] = survey
    except:
        survey = 'sdss5'

    try:
        SDSSC2BV = tfs.version
        sem_opts[tfs._ver_name] = SDSSC2BV
        sem_opts['survey'] = survey
        sem_opts['SDSSC2BV'] = SDSSC2BV
        sem_opts['VER_NAME'] = tfs._ver_name
    except:
        SDSSC2BV = '1'
        sem_opts = {}

    return SDSSC2BV, survey, sem_opts


def hdr2ver(hdr):
    pattern = re.compile(r"^(?:SDSSC2BV|SDSS[6-9]\d*CBV)$")
    versions = {}

    for key, value in hdr.items():
        name = key.decode() if isinstance(key, bytes) else key
        if pattern.fullmatch(name):
            versions[name] = value

    return versions

def card2col(card):
    pattern = re.compile(r"^SDSS(?P<generation>[6-9]\d*)CBV$")

    if card == 'SDSSC2BV':
        return 'SDSS5_TARGET_FLAG'
    match = pattern.fullmatch(card)
    return f"sdss{match.group('generation')}" if match else None

def card2survey(card):
    pattern = re.compile(r"^SDSS(?P<generation>[6-9]\d*)CBV$")
    match = pattern.fullmatch(card)
    return match.group('generation') if match else None