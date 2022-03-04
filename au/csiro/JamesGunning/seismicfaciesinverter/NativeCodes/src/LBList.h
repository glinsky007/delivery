// Linked list

// LL_BSIZE should be about expected number of neighbours in graph structure

#ifndef __LBLIST_H__
#define __LBLIST_H__

#define LL_BSIZE 4  // make no larger than representable with char
typedef unsigned char BlockType;

//The type of data stored in the linked list
typedef void * ListType;

class LBList{

public: 
    void add(ListType item);
    inline bool isEmpty(){if (m_head == 0) return(true); else return(false);};
    inline LBList(){m_head = 0; m_head_block_size = LL_BSIZE;}; 
    ~LBList();

    // Next three functins are for the linked list traversal
    inline void rewind(){m_cursor = m_head; m_cursor_ind = 0;};
    ListType next();
    bool hasNext();

private:
    typedef struct LLBlockStruct
	{
	  ListType m_item[LL_BSIZE];
	  struct LLBlockStruct *m_next;
    } LLBlock;

    LLBlock *m_head;
    // Remembers the number of elements in the head block, since it may not be full
    BlockType m_head_block_size;
    // For block traversal, points to current element in the current block
    BlockType m_cursor_ind;
    // For block traversal, points to current block in the linked list
    LLBlock *m_cursor;
};

#endif
