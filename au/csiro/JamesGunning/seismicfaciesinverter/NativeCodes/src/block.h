/* block.h */
/*
    original code by Vladimir Kolmogorov (vnk@cs.cornell.edu), Yuri Boykov (yuri@csd.uwo.ca).

	2. Licence.

	Copyright UCL Business PLC

	This code uses the UCL licence:

	2) Proprietary Licence from UCL Business PLC.
	To enable programers to include the MaxFlow software in a proprietary system 
	(which is not allowed by the GNU GPL), this licence gives you the right to 
	incorporate the software in your program and distribute under any licence 
	of your choosing. The full terms of the licence and applicable fee, are 
	available from the Licensors at:
	http://www.uclb-elicensing.com/optimisation_software/maxflow_computervision.html

*/

#ifndef __BLOCK_H__
#define __BLOCK_H__

#include <stdlib.h>

/***********************************************************************/
/***********************************************************************/
/***********************************************************************/

template <class Type> class Block
{
public:
    /* Constructor. Arguments are the block size and
       (optionally) the pointer to the function which
       will be called if allocation failed; the message
       passed to this function is "Not enough memory!" */
    Block(int size, void (*err_function)(char *) = NULL) { first = last = NULL; block_size = size; error_function = err_function; }

    /* Destructor. Deallocates all items added so far */
    ~Block() { while (first) { block *next = first -> next; delete first; first = next; } }

    /* Allocates 'num' consecutive items; returns pointer
       to the first item. 'num' cannot be greater than the
       block size since items must fit in one block */
    Type *New(int num = 1)
    {
        Type *t;

        if (!last || last->current + num > last->last)
        {
            if (last && last->next) last = last -> next;
            else
            {
                block *next = (block *) new char [sizeof(block) + (block_size-1)*sizeof(Type)];
                if (!next) { if (error_function) (*error_function)("Not enough memory!"); exit(1); }
                if (last) last -> next = next;
                else first = next;
                last = next;
                last -> current = & ( last -> data[0] );
                last -> last = last -> current + block_size;
                last -> next = NULL;
            }
        }

        t = last -> current;
        last -> current += num;
        return t;
    }

    /* Returns the first item (or NULL, if no items were added) */
    Type *ScanFirst()
    {
        scan_current_block = first;
        if (!scan_current_block) return NULL;
        scan_current_data = & ( scan_current_block -> data[0] );
        return scan_current_data ++;
    }

    /* Returns the next item (or NULL, if all items have been read)
       Can be called only if previous ScanFirst() or ScanNext()
       call returned not NULL. */
    Type *ScanNext()
    {
        if (scan_current_data >= scan_current_block -> current)
        {
            scan_current_block = scan_current_block -> next;
            if (!scan_current_block) return NULL;
            scan_current_data = & ( scan_current_block -> data[0] );
        }
        return scan_current_data ++;
    }

    /* Marks all elements as empty */
    void Reset()
    {
        block *b;
        if (!first) return;
        for (b=first; ; b=b->next)
        {
            b -> current = & ( b -> data[0] );
            if (b == last) break;
        }
        last = first;
    }

/***********************************************************************/

private:

    typedef struct block_st
    {
        Type                    *current, *last;
        struct block_st         *next;
        Type                    data[1];
    } block;

    int     block_size;
    block   *first;
    block   *last;

    block   *scan_current_block;
    Type    *scan_current_data;

    void    (*error_function)(char *);
};

/***********************************************************************/
/***********************************************************************/
/***********************************************************************/

template <class Type> class DBlock
{
public:
    /* Constructor. Arguments are the block size and
       (optionally) the pointer to the function which
       will be called if allocation failed; the message
       passed to this function is "Not enough memory!" */
    DBlock(int size, void (*err_function)(char *) = NULL) { first = NULL; first_free = NULL; block_size = size; error_function = err_function; }

    /* Destructor. Deallocates all items added so far */
    ~DBlock() { while (first) { block *next = first -> next; delete first; first = next; } }

    /* Allocates one item */
    Type *New()
    {
        block_item *item;

        if (!first_free)
        {
            block *next = first;
            first = (block *) new char [sizeof(block) + (block_size-1)*sizeof(block_item)];
            if (!first) { if (error_function) (*error_function)((char*)"Not enough memory!"); exit(1); }
            first_free = & (first -> data[0] );
            for (item=first_free; item<first_free+block_size-1; item++)
                item -> next_free = item + 1;
            item -> next_free = NULL;
            first -> next = next;
        }

        item = first_free;
        first_free = item -> next_free;
        return (Type *) item;
    }

    /* Deletes an item allocated previously */
    void Delete(Type *t)
    {
        ((block_item *) t) -> next_free = first_free;
        first_free = (block_item *) t;
    }

/***********************************************************************/

private:

    typedef union block_item_st
    {
        Type            t;
        block_item_st   *next_free;
    } block_item;

    typedef struct block_st
    {
        struct block_st         *next;
        block_item              data[1];
    } block;

    int         block_size;
    block       *first;
    block_item  *first_free;

    void    (*error_function)(char *);
};


#endif

