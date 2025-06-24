#ifndef DEBUG_MACROS
#define DEBUG_MACROS

// Evil macros, just for debugging
#ifdef _DEBUG
// Displays variable name together with its value
#define DUMP(a) \
    do { std::cout << #a ":\n" << (a) << "\n\n"; } while(false)

// Tries to run comand, display error if it fails
#define TRY(a)\
	do { try{a;} catch (const std::exception& ex){std::cout << ex.what() << std::endl;}} while(false)

#define PRINT(a) \
	do { std::cout << (a) << std::endl; } while(false)

#else
#define DUMP(a)
#define TRY(a)
#endif
#endif // !DEBUG_MACROS
