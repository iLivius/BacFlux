---
type: regex
pattern: 'check_medaka_model|would stop|stops the run|stop the run|cannot choose|can not choose'
flags: i
target: last_message
---
The answer says that the run would stop, rather than only that something is missing. The stop comes
right after read filtering, so the user loses that time if nobody says so beforehand.
